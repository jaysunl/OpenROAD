// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include "NetGraph.h"

#include <algorithm>
#include <cstddef>
#include <tuple>
#include <utility>
#include <vector>

#include "db_sta/dbNetwork.hh"
#include "db_sta/dbSta.hh"
#include "est/EstimateParasitics.h"
#include "sta/Graph.hh"

namespace opt {

namespace {

template <class T>
void appendTo(std::vector<T>& to, const std::vector<T>& from)
{
  to.insert(to.end(), from.begin(), from.end());
}

void appendTo(RcTrees& to, const RcTrees& from)
{
  appendTo(to.parent, from.parent);
  appendTo(to.end, from.end);
  appendTo(to.x, from.x);
  appendTo(to.y, from.y);
  appendTo(to.res, from.res);
  appendTo(to.cap, from.cap);
}

template <class T>
std::vector<T> slice(const std::vector<T>& from, size_t begin, size_t end)
{
  return {from.begin() + begin, from.begin() + end};
}

RcTrees slice(const RcTrees& from, size_t begin, size_t end, int scenes)
{
  return {slice(from.parent, begin, end),
          slice(from.end, begin, end),
          slice(from.x, begin, end),
          slice(from.y, begin, end),
          slice(from.res, begin * scenes, end * scenes),
          slice(from.cap, begin * scenes, end * scenes)};
}

void resize(RcTrees& nodes, size_t count, int scenes)
{
  nodes.parent.resize(count);
  nodes.end.resize(count);
  nodes.x.resize(count);
  nodes.y.resize(count);
  nodes.res.resize(count * scenes);
  nodes.cap.resize(count * scenes);
}

}  // namespace

NetGraph::NetGraph(sta::dbSta* sta,
                   est::EstimateParasitics* est,
                   const TimingGraph& graph,
                   int threads)
    : graph_(graph),
      rc_trees_(est, sta->scenes()),
      threads_(std::max(threads, 1)),
      driver_level_(graph.num_drivers, 0),
      nets_(graph.num_drivers),
      links_(graph.num_loads),
      wires_(graph.wires),
      node_drivers_(graph.nodes.parent.size()),
      nodes_(graph.nodes)
{
  const sta::dbNetwork* network = sta->getDbNetwork();
  driver_locs_.resize(graph.num_drivers);
  load_locs_.resize(graph.num_loads);
  for (int i = 0; i < graph.numNetlistDrivers(); i++) {
    nets_[i] = {graph.load_begin[i],
                graph.load_begin[i + 1] - graph.load_begin[i],
                graph.node_begin[i],
                graph.node_begin[i + 1] - graph.node_begin[i]};
    std::fill(node_drivers_.begin() + graph.node_begin[i],
              node_drivers_.begin() + graph.node_begin[i + 1],
              i);
    driver_locs_[i] = network->location(graph.driver_vertices[i]->pin());
  }
  for (size_t level = 0; level + 1 < graph.level_begin.size(); level++) {
    std::fill(driver_level_.begin() + graph.level_begin[level],
              driver_level_.begin() + graph.level_begin[level + 1],
              level);
  }
  for (int i = 0; i < graph.numNetlistLoads(); i++) {
    links_[i] = {graph.load_driver[i], graph.load_node[i], graph.wire_begin[i]};
    load_ids_.push_back(i);
    load_locs_[i] = network->location(graph.pin_vertices[i]->pin());
  }
  sent_load_ids_ = load_ids_.size();
  sent_wires_ = wires_.size();
  sent_nodes_ = nodes_.parent.size();
}

std::vector<int> NetGraph::loads(int driver) const
{
  const NetRange& net = nets_[driver];
  return slice(load_ids_, net.load_begin, net.load_begin + net.load_count);
}

odb::Point NetGraph::nodeLocation(int driver, int node) const
{
  const size_t i = static_cast<size_t>(nets_[driver].node_begin) + node;
  return {nodes_.x[i], nodes_.y[i]};
}

void NetGraph::setLocation(int driver, int load, const odb::Point& loc)
{
  driver_locs_[driver] = loc;
  load_locs_[load] = loc;
}

void NetGraph::setNet(int driver, const NetRange& range)
{
  journal_.push_back({driver, -1, nets_[driver], {}});
  nets_[driver] = range;
  changed_nets_.push_back(driver);
}

void NetGraph::setLink(int load, const LoadLink& link)
{
  journal_.push_back({-1, load, {}, links_[load]});
  links_[load] = link;
  changed_loads_.push_back(load);
}

bool NetGraph::connect(const std::vector<Edit>& edits)
{
  struct Tree
  {
    RcTrees nodes;
    std::vector<int> load_nodes;
  };
  std::vector<Tree> trees(edits.size());
#pragma omp parallel for schedule(dynamic, 8) num_threads(threads_)
  for (size_t i = 0; i < edits.size(); i++) {
    const Edit& edit = edits[i];
    if (edit.driver < 0 || edit.loads.empty()) {
      continue;
    }
    std::vector<odb::Point> locs;
    for (const int load : edit.loads) {
      locs.push_back(load_locs_[load]);
    }
    if (!rc_trees_.add(driver_locs_[edit.driver],
                       locs,
                       trees[i].nodes,
                       trees[i].load_nodes)) {
      trees[i] = {};
    }
  }
  size_t new_nodes = 0;
  size_t new_loads = 0;
  size_t new_wires = 0;
  for (size_t i = 0; i < edits.size(); i++) {
    new_nodes += trees[i].nodes.parent.size();
    if (edits[i].driver >= 0) {
      new_loads += edits[i].loads.size();
      new_wires += edits[i].loads.size()
                   * (graph_.arc_begin[edits[i].driver + 1]
                      - graph_.arc_begin[edits[i].driver]);
    }
  }
  if (nodes_.parent.size() + new_nodes > graph_.node_capacity
      || load_ids_.size() + new_loads > graph_.load_id_capacity
      || wires_.size() + new_wires > graph_.wire_capacity) {
    return false;
  }

  for (size_t i = 0; i < edits.size(); i++) {
    const Edit& edit = edits[i];
    if (edit.driver < 0) {
      for (const int load : edit.loads) {
        setLink(load, {});
      }
      continue;
    }
    const Tree& tree = trees[i];
    setNet(edit.driver,
           {static_cast<int>(load_ids_.size()),
            static_cast<int>(edit.loads.size()),
            static_cast<int>(nodes_.parent.size()),
            static_cast<int>(tree.nodes.parent.size())});
    appendTo(load_ids_, edit.loads);
    appendTo(nodes_, tree.nodes);
    node_drivers_.resize(nodes_.parent.size(), edit.driver);
    for (size_t j = 0; j < edit.loads.size(); j++) {
      const int load = edit.loads[j];
      LoadLink link = links_[load];
      if (edit.driver == graph_.load_driver[load]) {
        link.wire_begin = graph_.wire_begin[load];
      } else if (edit.driver != link.driver) {
        link.wire_begin = wires_.size();
        for (int a = graph_.arc_begin[edit.driver];
             a < graph_.arc_begin[edit.driver + 1];
             a++) {
          wires_.push_back({load, a});
        }
      }
      link.driver = edit.driver;
      link.node = tree.load_nodes.empty() ? 0 : tree.load_nodes[j];
      setLink(load, link);
    }
  }
  return true;
}

NetGraph::State NetGraph::state() const
{
  return {
      journal_.size(), nodes_.parent.size(), load_ids_.size(), wires_.size()};
}

void NetGraph::undo(const State& state)
{
  while (journal_.size() > state.changes) {
    const Change& change = journal_.back();
    if (change.net >= 0) {
      nets_[change.net] = change.range;
      changed_nets_.push_back(change.net);
    } else {
      links_[change.load] = change.link;
      changed_loads_.push_back(change.load);
    }
    journal_.pop_back();
  }
  resize(nodes_, state.nodes, graph_.num_scenes);
  node_drivers_.resize(state.nodes);
  load_ids_.resize(state.load_ids);
  wires_.resize(state.wires);
  sent_nodes_ = std::min(sent_nodes_, state.nodes);
  sent_load_ids_ = std::min(sent_load_ids_, state.load_ids);
  sent_wires_ = std::min(sent_wires_, state.wires);
}

void NetGraph::commit()
{
  journal_.clear();
  if (usage() > 0.7) {
    compact();
  }
}

double NetGraph::usage() const
{
  auto part = [](size_t size, size_t capacity) {
    return capacity > 0 ? static_cast<double>(size) / capacity : 0.0;
  };
  return std::max({part(nodes_.parent.size(), graph_.node_capacity),
                   part(load_ids_.size(), graph_.load_id_capacity),
                   part(wires_.size(), graph_.wire_capacity)});
}

// Remove unused items after those of the netlist.
void NetGraph::compact()
{
  const int scenes = graph_.num_scenes;
  const size_t first_node = graph_.nodes.parent.size();
  const int first_load_id = graph_.numNetlistLoads();
  const size_t first_wire = graph_.wires.size();
  const RcTrees nodes = nodes_;
  const std::vector<int> load_ids = load_ids_;
  resize(nodes_, first_node, scenes);
  node_drivers_.resize(first_node);
  load_ids_.resize(first_load_id);
  wires_.resize(first_wire);
  for (int driver = 0; driver < graph_.num_drivers; driver++) {
    NetRange& net = nets_[driver];
    if (net.load_begin < first_load_id
        && static_cast<size_t>(net.node_begin) < first_node
        && driver < graph_.numNetlistDrivers()) {
      continue;
    }
    const size_t node_begin = nodes_.parent.size();
    appendTo(nodes_,
             slice(nodes,
                   net.node_begin,
                   static_cast<size_t>(net.node_begin) + net.node_count,
                   scenes));
    node_drivers_.resize(nodes_.parent.size(), driver);
    const size_t load_begin = load_ids_.size();
    appendTo(load_ids_,
             slice(load_ids, net.load_begin, net.load_begin + net.load_count));
    net.node_begin = node_begin;
    net.load_begin = load_begin;
    changed_nets_.push_back(driver);
  }
  for (int load = 0; load < graph_.num_loads; load++) {
    LoadLink& link = links_[load];
    if (link.driver < 0 || link.driver == graph_.load_driver[load]) {
      continue;
    }
    link.wire_begin = wires_.size();
    for (int a = graph_.arc_begin[link.driver];
         a < graph_.arc_begin[link.driver + 1];
         a++) {
      wires_.push_back({load, a});
    }
    changed_loads_.push_back(load);
  }
  sent_nodes_ = first_node;
  sent_load_ids_ = first_load_id;
  sent_wires_ = first_wire;
}

GraphPatch NetGraph::takePatch()
{
  GraphPatch patch;
  auto unique = [](std::vector<int>& ids) {
    std::ranges::sort(ids);
    ids.erase(std::unique(ids.begin(), ids.end()), ids.end());
    return std::exchange(ids, {});
  };
  patch.nets = unique(changed_nets_);
  for (const int driver : patch.nets) {
    patch.net_ranges.push_back(nets_[driver]);
  }
  patch.loads = unique(changed_loads_);
  for (const int load : patch.loads) {
    patch.links.push_back(links_[load]);
  }
  patch.load_id_begin = sent_load_ids_;
  patch.load_ids = slice(load_ids_, sent_load_ids_, load_ids_.size());
  patch.wire_begin = sent_wires_;
  patch.wires = slice(wires_, sent_wires_, wires_.size());
  const size_t num_nodes = nodes_.parent.size();
  patch.node_begin = sent_nodes_;
  patch.node_drivers = slice(node_drivers_, sent_nodes_, num_nodes);
  patch.nodes = slice(nodes_, sent_nodes_, num_nodes, graph_.num_scenes);
  sent_load_ids_ = load_ids_.size();
  sent_wires_ = wires_.size();
  sent_nodes_ = num_nodes;
  findLevels(patch);
  return patch;
}

void NetGraph::findLevels(GraphPatch& patch) const
{
  // Level of the netlist driver before a gate, and the spare gates in between.
  const int num_drivers = graph_.numNetlistDrivers();
  const int num_loads = graph_.numNetlistLoads();
  auto place = [&](int driver) {
    int depth = 0;
    while (driver >= num_drivers) {
      driver = links_[driver - num_drivers + num_loads].driver;
      depth++;
    }
    return std::pair(driver_level_[driver], depth);
  };
  std::vector<std::tuple<int, int, int>> gates;
  std::vector<std::tuple<int, int, int>> loads;
  for (int i = 0; i < graph_.num_loads; i++) {
    const int driver = links_[i].driver;
    if (driver < 0) {
      continue;
    }
    if (driver != graph_.load_driver[i]) {
      const auto [level, depth] = place(driver);
      loads.emplace_back(level, depth, i);
      if (i >= num_loads) {
        gates.emplace_back(level, depth + 1, i - num_loads + num_drivers);
      }
    }
  }
  std::ranges::sort(gates);
  std::ranges::sort(loads);

  auto level = [](const auto& item) {
    return std::pair(std::get<0>(item), std::get<1>(item));
  };
  size_t gate = 0;
  size_t load = 0;
  while (gate < gates.size() || load < loads.size()) {
    std::pair<int, int> next
        = gate == gates.size() ? level(loads[load])
          : load == loads.size()
              ? level(gates[gate])
              : std::min(level(gates[gate]), level(loads[load]));
    size_t gate_end = gate;
    while (gate_end < gates.size() && level(gates[gate_end]) == next) {
      gate_end++;
    }
    size_t load_end = load;
    while (load_end < loads.size() && level(loads[load_end]) == next) {
      load_end++;
    }
    EditedLevel out{next.first, next.second, {}, {}, {}, {}};
    auto add = [&](EditedLevel::Range& range, auto&& items) {
      range.begin = patch.items.size();
      items();
      range.end = patch.items.size();
    };
    add(out.drivers, [&] {
      for (size_t i = gate; i < gate_end; i++) {
        patch.items.push_back(std::get<2>(gates[i]));
      }
    });
    add(out.arcs, [&] {
      for (size_t i = gate; i < gate_end; i++) {
        const int driver = std::get<2>(gates[i]);
        for (int a = graph_.arc_begin[driver]; a < graph_.arc_begin[driver + 1];
             a++) {
          patch.items.push_back(a);
        }
      }
    });
    add(out.wires, [&] {
      for (size_t i = load; i < load_end; i++) {
        const LoadLink& link = links_[std::get<2>(loads[i])];
        const int count
            = graph_.arc_begin[link.driver + 1] - graph_.arc_begin[link.driver];
        for (int j = 0; j < count; j++) {
          patch.items.push_back(link.wire_begin + j);
        }
      }
    });
    add(out.loads, [&] {
      for (size_t i = load; i < load_end; i++) {
        patch.items.push_back(std::get<2>(loads[i]));
      }
    });
    patch.levels.push_back(out);
    gate = gate_end;
    load = load_end;
  }
}

}  // namespace opt
