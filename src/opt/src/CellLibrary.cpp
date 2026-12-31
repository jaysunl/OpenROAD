// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include "CellLibrary.h"

#include <algorithm>
#include <memory>
#include <string>
#include <vector>

#include "db_sta/dbNetwork.hh"
#include "db_sta/dbSta.hh"
#include "sta/ArcDelayCalc.hh"
#include "sta/Delay.hh"
#include "sta/EquivCells.hh"
#include "sta/Liberty.hh"
#include "sta/MinMax.hh"
#include "sta/Network.hh"
#include "sta/PortDirection.hh"
#include "sta/Scene.hh"
#include "sta/TimingArc.hh"
#include "sta/TimingRole.hh"

namespace opt {

namespace {

std::string portKey(const sta::LibertyCell* cell)
{
  std::vector<std::string> names;
  sta::LibertyCellPortIterator it(cell);
  while (it.hasNext()) {
    const sta::LibertyPort* port = it.next();
    names.push_back(port->name()
                    + (port->direction()->isAnyOutput() ? ">" : "<"));
  }
  std::ranges::sort(names);
  std::string key;
  for (const std::string& n : names) {
    key += n + ",";
  }
  return key;
}

}  // namespace

CellLibrary::CellLibrary(sta::dbSta* sta)
    : sta_(sta), db_network_(sta->getDbNetwork())
{
}

bool CellLibrary::dontUse(const sta::LibertyCell* cell) const
{
  auto it = dont_use_override_.find(cell->name());
  return it != dont_use_override_.end() ? it->second : cell->dontUse();
}

void CellLibrary::setDontUse(const sta::LibertyCell* cell, bool dont_use)
{
  dont_use_override_[cell->name()] = dont_use;
  invalidate();
}

void CellLibrary::resetDontUse()
{
  dont_use_override_.clear();
  invalidate();
}

void CellLibrary::invalidate()
{
  initialized_ = false;
  buffers_.clear();
  inverters_.clear();
  equiv_.clear();
}

void CellLibrary::init()
{
  if (initialized_) {
    return;
  }
  network_ = sta_->network();
  buffers_.clear();
  inverters_.clear();
  equiv_.clear();

  std::map<std::string, std::vector<sta::LibertyCell*>> buckets;
  std::unique_ptr<sta::LibertyLibraryIterator> lib_iter(
      network_->libertyLibraryIterator());
  while (lib_iter->hasNext()) {
    sta::LibertyLibrary* lib = lib_iter->next();
    sta::LibertyCellIterator cell_iter(lib);
    while (cell_iter.hasNext()) {
      sta::LibertyCell* cell = cell_iter.next();
      if (network_->findLibertyCell(cell->name()) != cell
          || db_network_->staToDb(cell) == nullptr) {
        continue;
      }
      const bool dont_use = dontUse(cell);
      buckets[portKey(cell)].push_back(cell);
      if (cell->isBuffer() && !dont_use) {
        buffers_.push_back(cell);
      }
      if (cell->isInverter() && !dont_use) {
        inverters_.push_back(cell);
      }
    }
  }

  for (auto& [key, cells] : buckets) {
    std::vector<std::vector<sta::LibertyCell*>> classes;
    for (sta::LibertyCell* cell : cells) {
      auto it = std::ranges::find_if(classes, [cell](const auto& members) {
        return sta::equivCells(members.front(), cell);
      });
      if (it == classes.end()) {
        classes.push_back({cell});
      } else {
        it->push_back(cell);
      }
    }
    for (const auto& members : classes) {
      std::vector<sta::LibertyCell*> usable;
      for (sta::LibertyCell* m : members) {
        if (!dontUse(m)) {
          usable.push_back(m);
        }
      }
      std::ranges::sort(usable, [](auto* a, auto* b) {
        if (a->area() != b->area()) {
          return a->area() < b->area();
        }
        return leakage(a) < leakage(b);
      });
      // Instances of dont_use cells can still be resized.
      for (sta::LibertyCell* m : members) {
        equiv_[m] = usable;
      }
    }
  }

  std::ranges::sort(buffers_, [](auto* a, auto* b) {
    return driveResistance(a) > driveResistance(b);
  });
  initialized_ = true;
}

const std::vector<sta::LibertyCell*>& CellLibrary::equivCells(
    const sta::LibertyCell* cell) const
{
  auto it = equiv_.find(cell);
  return it == equiv_.end() ? empty_ : it->second;
}

float CellLibrary::driveResistance(const sta::LibertyCell* cell)
{
  float res = 0.0f;
  sta::LibertyCellPortIterator it(cell);
  while (it.hasNext()) {
    const sta::LibertyPort* port = it.next();
    if (port->direction()->isAnyOutput()) {
      res = std::max(res, port->driveResistance());
    }
  }
  return res;
}

float CellLibrary::leakage(const sta::LibertyCell* cell)
{
  float leak = 0.0f;
  bool exists = false;
  cell->leakagePower(leak, exists);
  return exists ? leak : 0.0f;
}

void CellLibrary::gateDelay(const sta::LibertyPort* out,
                            float in_slew,
                            float load_cap,
                            const sta::Scene* scene,
                            float& delay,
                            float& slew) const
{
  delay = 0.0f;
  slew = 0.0f;
  const sta::LibertyCell* cell = out->libertyCell();
  sta::ArcDelayCalc* dcalc = sta_->arcDelayCalc();
  for (const sta::TimingArcSet* arc_set : cell->timingArcSets()) {
    if (arc_set->to() != out || arc_set->role()->isTimingCheck()) {
      continue;
    }
    for (const sta::TimingArc* arc : arc_set->arcs()) {
      sta::LoadPinIndexMap load_pin_index_map(network_);
      sta::ArcDcalcResult r = dcalc->gateDelay(nullptr,
                                               arc,
                                               in_slew,
                                               load_cap,
                                               nullptr,
                                               load_pin_index_map,
                                               scene,
                                               sta::MinMax::max());
      delay = std::max(delay, sta::delayAsFloat(r.gateDelay()));
      slew = std::max(slew, sta::delayAsFloat(r.drvrSlew()));
    }
  }
}

float CellLibrary::maxLoadForSlew(const sta::LibertyPort* out,
                                  float in_slew,
                                  float max_slew,
                                  const sta::Scene* scene) const
{
  const auto key = std::make_tuple(
      out, scene, static_cast<int>(max_slew * 1e13f));  // 0.1 ps
  if (auto it = max_load_cache_.find(key); it != max_load_cache_.end()) {
    return it->second;
  }
  const float res = out->driveResistance();
  float result = kInf;
  if (res > 0.0f) {
    auto slewAt = [&](double cap) {
      float d, s;
      gateDelay(out, in_slew, static_cast<float>(cap), scene, d, s);
      return s;
    };
    double lo = 0.0;
    double hi = max_slew / res * 2.0;
    while (slewAt(hi) < max_slew && hi < 1e-9) {  // 1 nF
      lo = hi;
      hi *= 2.0;
    }
    while (hi - lo > 0.01 * hi) {
      const double mid = 0.5 * (lo + hi);
      (slewAt(mid) <= max_slew ? lo : hi) = mid;
    }
    result = static_cast<float>(lo);
  }
  max_load_cache_[key] = result;
  return result;
}

float CellLibrary::inputCap(const sta::LibertyPort* in,
                            const sta::Scene* scene) const
{
  if (in == nullptr) {
    return 0.0f;
  }
  const sta::LibertyPort* p = in->scenePort(scene, sta::MinMax::max());
  return (p ? p : in)->capacitance(sta::MinMax::max());
}

float CellLibrary::capLimit(const sta::LibertyPort* out,
                            const sta::Scene* scene) const
{
  const sta::LibertyPort* p = out->scenePort(scene, sta::MinMax::max());
  float limit = 0.0f;
  bool exists = false;
  (p ? p : out)->capacitanceLimit(sta::MinMax::max(), limit, exists);
  return exists && limit > 0.0f ? limit : kInf;
}

}  // namespace opt