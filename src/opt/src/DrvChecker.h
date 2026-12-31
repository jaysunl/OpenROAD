// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#pragma once

#include <algorithm>
#include <vector>

namespace sta {
class dbSta;
class Pin;
class Scene;
}  // namespace sta

namespace opt {

struct DrvStatus
{
  static constexpr float kInf = 1e30f;
  float slew_slack = kInf;
  float cap_slack = kInf;
  float fanout_slack = kInf;
  float slew_limit = kInf;
  float cap_limit = kInf;
  float fanout_limit = 0.0f;
  const sta::Scene* worst_scene = nullptr;
  std::vector<float> scene_slack;

  bool needsRepair() const
  {
    return slew_slack < 0.0f || cap_slack < 0.0f || fanout_slack < 0.0f;
  }
  // Check the limits without margins.
  bool isViolated() const
  {
    return fanout_slack < 0.0f || std::ranges::any_of(scene_slack, [](float s) {
             return s < 0.0f;
           });
  }
  float worstNormalized() const;
};

class DrvChecker
{
 public:
  explicit DrvChecker(sta::dbSta* sta);
  void init();
  DrvStatus check(const sta::Pin* drvr);
  // Driver first, then the other pins on the net.
  std::vector<const sta::Pin*> netPins(const sta::Pin* drvr) const;

  static constexpr float kSlewMargin = 0.9f;
  static constexpr float kCapMargin = 0.9f;

  // checkFanout uses 0 or INF for no limit.
  static bool hasFanoutLimit(float limit)
  {
    return limit > 0.0f && limit < 1e6f;
  }

 private:
  sta::dbSta* sta_;
};

}  // namespace opt
