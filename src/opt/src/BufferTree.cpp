// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include "BufferTree.h"

#include <algorithm>
#include <cstdlib>
#include <limits>
#include <memory>
#include <utility>
#include <vector>

#include "CellLibrary.h"
#include "DrvChecker.h"
#include "db_sta/dbNetwork.hh"
#include "db_sta/dbSta.hh"
#include "est/EstimateParasitics.h"
#include "est/SteinerTree.h"
#include "sta/Delay.hh"
#include "sta/Graph.hh"
#include "sta/Liberty.hh"
#include "sta/MinMax.hh"
#include "sta/Network.hh"
#include "sta/Scene.hh"
#include "sta/Transition.hh"

namespace opt {

namespace {
constexpr float kInf = CellLibrary::kInf;
constexpr float kBigRequired = 1.0f;  // 1 s, for unconstrained loads
}  // namespace

BufferTree::BufferTree(sta::dbSta* sta,
                       est::EstimateParasitics* est,
                       const CellLibrary& lib)
    : sta_(sta),
      db_network_(sta->getDbNetwork()),
      network_(sta->network()),
      est_(est),
      lib_(lib)
{
}

float BufferTree::driveLimit(const sta::LibertyPort* out) const
{
  float m = lib_.capLimit(out, scene_);
  if (m < kInf) {
    m *= DrvChecker::kCapMargin;
  }
  if (slew_target_ < kInf) {
    m = std::min(m, lib_.maxLoadForSlew(out, in_slew_, slew_target_, scene_));
  }
  return m;
}

float BufferTree::drvrDelay(float cap) const
{
  if (drvr_port_ == nullptr) {
    return 0.0f;
  }
  float d, s;
  lib_.gateDelay(drvr_port_, in_slew_, cap, scene_, d, s);
  return d;
}

float BufferTree::loadRequired(const sta::Pin* pin) const
{
  sta::Vertex* v = sta_->graph()->pinLoadVertex(pin);
  if (v == nullptr) {
    return kBigRequired;
  }
  const sta::SceneSeq one{const_cast<sta::Scene*>(scene_)};
  const float req = sta::delayAsFloat(sta_->required(
      v, sta::RiseFallBoth::riseFall(), one, sta::MinMax::max()));
  return req > 1e20f ? kBigRequired : req;
}

BufferPlan BufferTree::plan(const sta::Pin* drvr,
                            const DrvStatus& st,
                            int dbu_per_um)
{
  BufferPlan result;
  scene_ = st.worst_scene ? st.worst_scene : sta_->scenes().front();
  slew_target_
      = st.slew_limit < kInf ? st.slew_limit * DrvChecker::kSlewMargin : kInf;
  in_slew_ = slew_target_ < kInf ? 0.5f * slew_target_ : 50e-12f;
  fanout_limit_ = (st.fanout_limit > 0.0f && st.fanout_limit < 1e6f)
                      ? static_cast<int>(st.fanout_limit)
                      : std::numeric_limits<int>::max();
  r_per_m_ = est_->wireSignalResistance(scene_);
  c_per_m_ = est_->wireSignalCapacitance(scene_);
  dbu_to_m_ = 1e-6 / dbu_per_um;
  seg_len_dbu_ = static_cast<int>(kSegLenUm * dbu_per_um);

  buf_max_load_.clear();
  max_drivable_ = 0.0f;
  for (sta::LibertyCell* buf : lib_.buffers()) {
    sta::LibertyPort *in, *out;
    buf->bufferPorts(in, out);
    buf_max_load_.push_back(driveLimit(out));
    max_drivable_ = std::max(max_drivable_, buf_max_load_.back());
  }
  drvr_port_ = network_->libertyPort(drvr);
  drvr_max_load_ = drvr_port_ ? driveLimit(drvr_port_) : kInf;
  if (st.cap_limit < kInf) {
    drvr_max_load_
        = std::min(drvr_max_load_, st.cap_limit * DrvChecker::kCapMargin);
  }
  max_drivable_ = std::max(max_drivable_, drvr_max_load_);

  std::unique_ptr<est::SteinerTree> tree(est_->makeSteinerTree(drvr));
  if (!tree || tree->pinCount() > kMaxLoads + 1) {
    return result;
  }
  const int root = tree->drvrPt();
  if (root == est::SteinerTree::kNullPt) {
    return result;
  }
  const int n = tree->branchCount();
  adj_.assign(n, {});
  for (int i = 0; i < n; i++) {
    const int j = tree->branch(i).n;
    if (j != i) {
      adj_[i].push_back(j);
      adj_[j].push_back(i);
    }
  }
  visited_.clear();
  const Options opts = build(tree.get(), est::SteinerTree::kNullPt, root);

  // Pick the cheapest tree within kSlackThreshold of the best slack.
  auto feasible = [&](const Option& o) {
    return o.cap <= drvr_max_load_ && o.fanout <= fanout_limit_;
  };
  const Option* best = nullptr;
  float best_slack = -kInf;
  for (const Option& o : opts) {
    if (feasible(o)) {
      const float slack = o.req - drvrDelay(o.cap);
      if (slack > best_slack) {
        best_slack = slack;
        best = &o;
      }
    }
  }
  if (best == nullptr) {
    return result;
  }
  const Option* pick = best;
  float pick_slack = best_slack;
  for (const Option& o : opts) {
    if (feasible(o) && o.cost < pick->cost) {
      const float slack = o.req - drvrDelay(o.cap);
      if (slack >= best_slack - kSlackThreshold) {
        pick = &o;
        pick_slack = slack;
      }
    }
  }
  result.feasible = true;
  result.root = pick->node;
  result.cost = pick->cost;
  result.buffers = pick->buffers;
  result.slack = pick_slack;
  return result;
}

BufferTree::Options BufferTree::build(est::SteinerTree* tree, int from, int to)
{
  Options opts;
  const odb::Point loc = tree->location(to);
  const sta::PinSeq* pins = tree->pins(to);
  if (pins && visited_.insert({loc.x(), loc.y()}).second) {
    for (const sta::Pin* pin : *pins) {
      if (network_->isLoad(pin)) {
        Options one{loadOption(pin, loc)};
        opts = opts.empty() ? one : merge(opts, one);
      }
    }
  }
  for (const int adj : adj_[to]) {
    if (adj == from) {
      continue;
    }
    Options child = build(tree, to, adj);
    if (!child.empty()) {
      opts = opts.empty() ? std::move(child) : merge(opts, child);
    }
  }
  if (!opts.empty() && from != est::SteinerTree::kNullPt) {
    opts = addWire(std::move(opts), loc, tree->location(from));
  }
  return opts;
}

BufferTree::Option BufferTree::loadOption(const sta::Pin* pin,
                                          const odb::Point& loc) const
{
  auto node = std::make_shared<BtNode>();
  node->kind = BtNode::kLoad;
  node->loc = loc;
  node->load = pin;
  return Option{lib_.inputCap(network_->libertyPort(pin), scene_),
                loadRequired(pin),
                0.0f,
                1,
                0,
                node};
}

BufferTree::Options BufferTree::merge(const Options& a, const Options& b)
{
  Options out;
  out.reserve(a.size() * b.size());
  for (const Option& x : a) {
    for (const Option& y : b) {
      auto node = std::make_shared<BtNode>();
      node->kind = BtNode::kJunction;
      node->loc = x.node->loc;
      node->a = x.node;
      node->b = y.node;
      out.push_back(Option{x.cap + y.cap,
                           std::min(x.req, y.req),
                           x.cost + y.cost,
                           x.fanout + y.fanout,
                           x.buffers + y.buffers,
                           node});
    }
  }
  prune(out);
  return out;
}

BufferTree::Options BufferTree::addWire(Options opts,
                                        odb::Point child,
                                        const odb::Point& parent)
{
  // Buffer locations from child to parent, x first and then y.
  opts = withBuffers(opts, child);
  int remaining
      = std::abs(parent.x() - child.x()) + std::abs(parent.y() - child.y());
  while (remaining > 0) {
    int step = std::min(remaining, seg_len_dbu_);
    remaining -= step;
    const int dx = std::clamp(parent.x() - child.x(), -step, step);
    child.setX(child.x() + dx);
    step -= std::abs(dx);
    const int dy = std::clamp(parent.y() - child.y(), -step, step);
    child.setY(child.y() + dy);
    wire(opts, std::abs(dx) + std::abs(dy));
    if (remaining > 0) {
      opts = withBuffers(opts, child);
    }
  }
  return opts;
}

void BufferTree::wire(Options& opts, int len_dbu) const
{
  const double len_m = len_dbu * dbu_to_m_;
  const float r = static_cast<float>(r_per_m_ * len_m);
  const float c = static_cast<float>(c_per_m_ * len_m);
  for (Option& o : opts) {
    o.req -= r * (0.5f * c + o.cap);  // Elmore
    o.cap += c;
  }
  prune(opts);
}

BufferTree::Options BufferTree::withBuffers(const Options& opts,
                                            const odb::Point& loc)
{
  Options out = opts;
  const auto& buffers = lib_.buffers();
  for (const Option& o : opts) {
    for (size_t b = 0; b < buffers.size(); b++) {
      if (o.cap > buf_max_load_[b]) {
        continue;
      }
      sta::LibertyPort *in, *out_port;
      buffers[b]->bufferPorts(in, out_port);
      float d, s;
      lib_.gateDelay(out_port, in_slew_, o.cap, scene_, d, s);
      auto node = std::make_shared<BtNode>();
      node->kind = BtNode::kBuffer;
      node->loc = loc;
      node->buffer = buffers[b];
      node->a = o.node;
      out.push_back(Option{lib_.inputCap(in, scene_),
                           o.req - d,
                           o.cost + buffers[b]->area(),
                           1,
                           o.buffers + 1,
                           node});
    }
  }
  prune(out);
  return out;
}

void BufferTree::prune(Options& opts) const
{
  std::erase_if(opts, [&](const Option& o) {
    return o.cap > max_drivable_ || o.fanout > fanout_limit_;
  });
  std::ranges::sort(opts, [](const Option& a, const Option& b) {
    return a.cap != b.cap ? a.cap < b.cap : a.req > b.req;
  });
  Options keep;
  for (const Option& x : opts) {
    const bool dominated = std::ranges::any_of(keep, [&](const Option& k) {
      return k.cap <= x.cap && k.req >= x.req && k.cost <= x.cost
             && k.fanout <= x.fanout;
    });
    if (!dominated) {
      keep.push_back(x);
    }
  }
  if (keep.size() > kMaxOptions) {
    std::sort(keep.begin() + 1,
              keep.end(),
              [](const Option& a, const Option& b) { return a.req > b.req; });
    keep.resize(kMaxOptions);
  }
  opts.swap(keep);
}

}  // namespace opt
