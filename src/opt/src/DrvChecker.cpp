// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include "DrvChecker.h"

#include <algorithm>
#include <memory>
#include <vector>

#include "db_sta/dbSta.hh"
#include "sta/Delay.hh"
#include "sta/Graph.hh"
#include "sta/MinMax.hh"
#include "sta/Mode.hh"
#include "sta/Network.hh"
#include "sta/Scene.hh"
#include "sta/Transition.hh"

namespace opt {

namespace {
float norm(float slack, float limit)
{
  return (limit > 0.0f && limit < DrvStatus::kInf) ? slack / limit
                                                   : DrvStatus::kInf;
}
}  // namespace

float DrvStatus::worstNormalized() const
{
  return std::min({norm(slew_slack, slew_limit),
                   norm(cap_slack, cap_limit),
                   norm(fanout_slack, fanout_limit)});
}

DrvChecker::DrvChecker(sta::dbSta* sta) : sta_(sta)
{
}

void DrvChecker::init()
{
  for (sta::Mode* mode : sta_->modes()) {
    sta_->ensureClkNetwork(mode);
  }
  sta_->checkSlewsPreamble();
  sta_->checkCapacitancesPreamble(sta_->scenes());
  sta_->checkFanoutPreamble();
  sta_->findDelays();
}

std::vector<const sta::Pin*> DrvChecker::netPins(const sta::Pin* drvr) const
{
  std::vector<const sta::Pin*> pins{drvr};
  sta::Network* network = sta_->network();
  if (const sta::Net* net = network->net(drvr)) {
    std::unique_ptr<sta::NetPinIterator> it(network->pinIterator(net));
    while (it->hasNext()) {
      const sta::Pin* pin = it->next();
      if (pin != drvr) {
        pins.push_back(pin);
      }
    }
  }
  return pins;
}

DrvStatus DrvChecker::check(const sta::Pin* drvr)
{
  DrvStatus s;
  const sta::SceneSeq& scenes = sta_->scenes();
  s.scene_slack.assign(scenes.size(), DrvStatus::kInf);
  const std::vector<const sta::Pin*> pins = netPins(drvr);
  const sta::MinMax* max = sta::MinMax::max();
  float worst = DrvStatus::kInf;

  for (size_t si = 0; si < scenes.size(); si++) {
    const sta::SceneSeq one{scenes[si]};
    for (const sta::Pin* pin : pins) {
      sta::Slew slew;
      float limit, slack;
      const sta::RiseFall* rf = nullptr;
      const sta::Scene* sc = nullptr;
      sta_->checkSlew(pin, one, max, false, slew, limit, slack, rf, sc);
      if (sc == nullptr || limit <= 0.0f) {
        continue;
      }
      const float value = sta::delayAsFloat(slew);
      const float m = limit * kSlewMargin - value;
      s.slew_limit = std::min(s.slew_limit, limit);
      s.slew_slack = std::min(s.slew_slack, m);
      s.scene_slack[si] = std::min(s.scene_slack[si], (limit - value) / limit);
      if (m / limit < worst) {
        worst = m / limit;
        s.worst_scene = scenes[si];
      }
    }
    float cap, limit, slack;
    const sta::RiseFall* rf = nullptr;
    const sta::Scene* sc = nullptr;
    sta_->checkCapacitance(drvr, one, max, cap, limit, slack, rf, sc);
    if (sc != nullptr && limit > 0.0f) {
      const float m = limit * kCapMargin - cap;
      s.cap_limit = std::min(s.cap_limit, limit);
      s.cap_slack = std::min(s.cap_slack, m);
      s.scene_slack[si] = std::min(s.scene_slack[si], (limit - cap) / limit);
      if (m / limit < worst) {
        worst = m / limit;
        s.worst_scene = scenes[si];
      }
    }
  }
  for (sta::Mode* mode : sta_->modes()) {
    float fanout, limit, slack;
    sta_->checkFanout(drvr, mode, max, fanout, limit, slack);
    if (hasFanoutLimit(limit)) {
      s.fanout_limit
          = s.fanout_limit > 0.0f ? std::min(s.fanout_limit, limit) : limit;
      s.fanout_slack = std::min(s.fanout_slack, limit - fanout);
    }
  }
  return s;
}

}  // namespace opt
