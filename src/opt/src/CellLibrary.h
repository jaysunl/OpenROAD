// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#pragma once

#include <map>
#include <string>
#include <tuple>
#include <unordered_map>
#include <vector>

namespace sta {
class dbSta;
class dbNetwork;
class Network;
class LibertyCell;
class LibertyPort;
class Scene;
}  // namespace sta

namespace opt {

class CellLibrary
{
 public:
  explicit CellLibrary(sta::dbSta* sta);
  void init();

  bool dontUse(const sta::LibertyCell* cell) const;
  void setDontUse(const sta::LibertyCell* cell, bool dont_use);
  void resetDontUse();

  const std::vector<sta::LibertyCell*>& buffers() const { return buffers_; }
  const std::vector<sta::LibertyCell*>& inverters() const { return inverters_; }
  const std::vector<sta::LibertyCell*>& equivCells(
      const sta::LibertyCell* cell) const;

  void gateDelay(const sta::LibertyPort* out,
                 float in_slew,
                 float load_cap,
                 const sta::Scene* scene,
                 float& delay,
                 float& slew) const;
  float maxLoadForSlew(const sta::LibertyPort* out,
                       float in_slew,
                       float max_slew,
                       const sta::Scene* scene) const;
  float inputCap(const sta::LibertyPort* in, const sta::Scene* scene) const;
  float capLimit(const sta::LibertyPort* out, const sta::Scene* scene) const;
  static float driveResistance(const sta::LibertyCell* cell);
  static float leakage(const sta::LibertyCell* cell);

  static constexpr float kInf = 1e30f;

 private:
  sta::dbSta* sta_;
  sta::dbNetwork* db_network_;
  sta::Network* network_ = nullptr;
  bool initialized_ = false;

  void invalidate();
  std::vector<sta::LibertyCell*> buffers_;
  std::vector<sta::LibertyCell*> inverters_;
  std::unordered_map<const sta::LibertyCell*, std::vector<sta::LibertyCell*>>
      equiv_;
  std::vector<sta::LibertyCell*> empty_;
  std::unordered_map<std::string, bool> dont_use_override_;
  mutable std::map<std::tuple<const sta::LibertyPort*, const sta::Scene*, int>,
                   float>
      max_load_cache_;
};

}  // namespace opt