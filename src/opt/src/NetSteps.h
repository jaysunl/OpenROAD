// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#pragma once

#include <climits>

#include "SizingSteps.h"
#include "TimerKernels.h"
#include "TimerSteps.h"

// Score buffer insertion and removal. Every load of a changed net is checked
// because the gradients do not see loads that become critical.
namespace opt {

constexpr int kMaxNetLoads = 400;
// A slower slew also delays the next cells.
constexpr float kSlewToDelay = 0.3f;

OPT_HD inline float sumSquares(float a, float b)
{
  return sqrtf(a * a + b * b);
}

// Inverse of sumSquares.
OPT_HD inline float otherSquare(float a, float b)
{
  return sqrtf(fmaxf(a * a - b * b, 0.0f));
}

struct NetTiming
{
  float delta[kMaxClasses];  // of the arrivals
  float slew;
};

struct NetEval
{
  const SizingView& s;
  const TimerView& t;

  OPT_HD explicit NetEval(const SizingView& view) : s(view), t(view.t) {}

  OPT_HD float distance(size_t node1, size_t node2) const
  {
    return fabsf(static_cast<float>(t.node_x[node1] - t.node_x[node2]))
           + fabsf(static_cast<float>(t.node_y[node1] - t.node_y[node2]));
  }

  // Driver output for a new load, from the tables only.
  OPT_HD NetTiming drive(int driver, int k, float old_cap, float new_cap) const
  {
    const int ap = k >> 1;
    const bool is_max = TimingGraph::isMax(ap);
    const int classes = t.num_classes;
    NetTiming timing;
    timing.slew = t.driver_slew[static_cast<size_t>(driver) * t.values() + k];
    float old_arrival[kMaxClasses];
    float arrival[kMaxClasses];
    for (int c = 0; c < classes; c++) {
      timing.delta[c] = 0.0f;
      old_arrival[c] = arrival[c] = initValue(is_max);
    }
    float old_slew = initValue(is_max);
    float slew = initValue(is_max);
    const float ratio = old_cap > 0.0f ? fmaxf(new_cap, 0.0f) / old_cap : 1.0f;
    for (int a = t.arc_begin[driver]; a < t.arc_begin[driver + 1]; a++) {
      const TimingArcData& arc = t.arcs[a];
      if (arc.to_rf != (k & 1) || !(arc.slew_aps >> ap & 1)) {
        continue;
      }
      const size_t from = static_cast<size_t>(arc.from_pin) * t.values()
                          + 2 * ap + arc.from_rf;
      const float in_slew = t.pin_slew[from];
      const float ceff
          = t.solutions[static_cast<size_t>(a) * t.num_aps + ap].ceff;
      const GateTables tables = t.gateTables(arc, ap);
      old_slew = merge(is_max, tables.slew(in_slew, ceff), old_slew);
      slew = merge(is_max, tables.slew(in_slew, ceff * ratio), slew);
      if (!(arc.arrival_aps >> ap & 1)) {
        continue;
      }
      const float old_delay = tables.delay(in_slew, ceff);
      const float delay = tables.delay(in_slew, ceff * ratio);
      for (int c = 0; c < classes; c++) {
        const float in = t.pin_arrival[from * classes + c];
        if (fabsf(in) < kNoValue) {
          old_arrival[c] = merge(is_max, in + old_delay, old_arrival[c]);
          arrival[c] = merge(is_max, in + delay, arrival[c]);
        }
      }
    }
    if (fabsf(slew) < kNoValue) {
      timing.slew = fmaxf(timing.slew + slew - old_slew, 0.0f);
    }
    for (int c = 0; c < classes; c++) {
      if (fabsf(arrival[c]) < kNoValue) {
        timing.delta[c] = arrival[c] - old_arrival[c];
      }
    }
    return timing;
  }

  // Ratio of ceff to the load cap.
  OPT_HD float shielding(int driver, int k, float cap) const
  {
    for (int a = t.arc_begin[driver]; a < t.arc_begin[driver + 1]; a++) {
      const TimingArcData& arc = t.arcs[a];
      if (arc.to_rf == (k & 1) && (arc.slew_aps >> (k >> 1) & 1)
          && cap > 0.0f) {
        const float ceff
            = t.solutions[static_cast<size_t>(a) * t.num_aps + (k >> 1)].ceff;
        return fminf(fmaxf(ceff / cap, 0.5f), 1.0f);
      }
    }
    return 1.0f;
  }

  // Delay and slew of a new gate, using the arcs of a spare gate.
  OPT_HD void gate(const CellFamily& family,
                   int cell,
                   int spare_driver,
                   int to_rf,
                   int ap,
                   float in_slew,
                   float cap,
                   float& delay,
                   float& slew) const
  {
    delay = slew = 0.0f;
    for (int a = t.arc_begin[spare_driver]; a < t.arc_begin[spare_driver + 1];
         a++) {
      if (t.arcs[a].to_rf == to_rf) {
        const int model
            = s.slot_models[family.model_begin + cell * family.num_slots
                            + s.arc_slots[a]];
        const GateTables tables{t.tables, t.table_data, t.models[model + ap]};
        delay = tables.delay(in_slew, cap);
        slew = tables.slew(in_slew, cap);
        return;
      }
    }
  }

  // Gain of a load for new arrivals and slew. Infeasible if the slew violates
  // the limit.
  OPT_HD float load(int load, int k, const float* delta, float slew) const
  {
    const int ap = k >> 1;
    const int classes = t.num_classes;
    const bool is_max = TimingGraph::isMax(ap);
    const size_t index = static_cast<size_t>(load) * t.values() + k;
    const float slew_delta = slew - t.pin_slew[index];
    if (is_max
        && !keepsLimit(slew,
                       t.pin_slew[index],
                       s.load_max_slew[static_cast<size_t>(load) * t.num_scenes
                                       + (k >> 2)])) {
      return kInfeasible;
    }
    float gain = t.pin_slew_grad[index] * slew_delta;
    for (int c = 0; c < classes; c++) {
      const float arrival = t.pin_arrival[index * classes + c];
      const float required = t.pin_required[index * classes + c];
      if (fabsf(arrival) >= kNoValue || fabsf(required) >= kNoValue) {
        continue;
      }
      const float slack = s.slack(is_max, arrival, required);
      float value = t.pin_arrival_grad[index * classes + c]
                    * s.usefulDelta(is_max, slack, delta[c]);
      const float worse
          = is_max ? delta[c] + kSlewToDelay * fmaxf(slew_delta, 0.f)
                   : -delta[c] - kSlewToDelay * fminf(slew_delta, 0.f);
      const float excess = worse - s.slack_share * fmaxf(slack, 0.0f);
      if (excess > 0.0f) {
        value = fminf(value, -s.guard_weight[ap] * excess);
      }
      gain += value;
    }
    return gain;
  }

  // Insert gates after a node, or near the driver for the non-critical loads of
  // a split. detour is the distance to the free sites.
  OPT_HD float insert(int driver,
                      int node,
                      int split,
                      const GateChoice& choice,
                      float detour) const
  {
    const NetRange& net = t.nets[driver];
    const int values = t.values();
    const int classes = t.num_classes;
    const bool pair = choice.cells[1] >= 0;
    const int spare = s.spare_drivers[pair];
    const int family_id = s.inst_family[s.driver_inst[spare]];
    const CellFamily& family = s.families[family_id];
    const int cell1 = choice.cells[0];
    const int cell2 = pair ? choice.cells[1] : cell1;
    const size_t node_index = static_cast<size_t>(net.node_begin) + node;
    const int node_end = t.node_end[node_index];
    const float wire = node > 0 ? distance(node_index,
                                           static_cast<size_t>(net.node_begin)
                                               + t.node_parent[node_index])
                                : 0.0f;
    auto moved = [&](int load) {
      if (split >= 0) {
        return (s.load_splits[load] >> split & 1) != 0;
      }
      const int load_node = t.links[load].node;
      return load_node >= node && load_node < node_end;
    };
    int fanout = 0;
    for (int i = 0; i < net.load_count; i++) {
      fanout += moved(t.load(net, i));
    }
    if (fanout > s.driver_max_fanout[spare]) {
      return kInfeasible;
    }

    double gain = 0.0;
    for (int k = 0; k < values; k++) {
      const int ap = k >> 1;
      const int scene = k >> 2;
      const float detour_cap = detour * s.unit_cap[scene];
      const float detour_res = detour * s.unit_res[scene];
      const size_t index = static_cast<size_t>(driver) * values + k;
      const float old_cap = s.loadCap(driver, k);
      const NodeMoments& moments = t.moments[node_index * values + k];
      float down;
      if (split >= 0) {
        down = old_cap - t.driver_cap[index]
               - s.split_caps[(static_cast<size_t>(driver) * kSplits + split)
                                  * values
                              + k];
      } else {
        down = static_cast<float>(moments.y1)
               - (node > 0 ? 0.5f * wire * s.unit_cap[scene]
                           : t.driver_cap[index]);
      }
      const float in_cap = s.inputCap(family, cell1, 0, k) + detour_cap;
      const float load_cap
          = (split >= 0
                 ? s.split_loads[(static_cast<size_t>(driver) * kSplits + split)
                                     * values
                                 + k]
                 : down)
            + detour_cap;
      const float cap_delta = in_cap - down;
      const size_t scene_index
          = static_cast<size_t>(driver) * t.num_scenes + scene;
      if ((k & 3) == 2) {
        const float* max_caps
            = s.max_caps + static_cast<size_t>(family.out_begin) * t.num_scenes
              + scene;
        if (load_cap > max_caps[cell2 * t.num_scenes]
            || !keepsLimit(
                old_cap + cap_delta, old_cap, s.driver_max_cap[scene_index])) {
          return kInfeasible;
        }
      }

      const NetTiming driven = drive(driver, k, old_cap, old_cap + cap_delta);
      const float path_res = s.path_res[node_index * t.num_scenes + scene];
      const float old_elmore = moments.elmore;
      const float elmore = fmaxf(old_elmore + path_res * cap_delta, 0.0f)
                           + detour_res * in_cap;
      const float old_slew = t.driver_slew[index];
      const float node_slew = sumSquares(old_slew, s.slew_factor * old_elmore);
      const float in_slew = sumSquares(driven.slew, s.slew_factor * elmore);
      if (TimingGraph::isMax(ap)
          && in_slew > s.load_max_slew[static_cast<size_t>(s.spare_load)
                                           * t.num_scenes
                                       + scene]) {
        return kInfeasible;
      }
      const float effective = shielding(driver, k, old_cap) * load_cap;
      float delay, slew;
      float energy;
      if (pair) {
        const int middle = k ^ 1;
        const float middle_cap = s.inputCap(family, cell2, 0, middle);
        float delay1, slew1;
        gate(family,
             cell1,
             spare,
             middle & 1,
             ap,
             in_slew,
             middle_cap,
             delay1,
             slew1);
        gate(family, cell2, spare, k & 1, ap, slew1, effective, delay, slew);
        delay += delay1;
        energy = s.energy(family, cell1, 0, scene, in_slew, middle_cap)
                 + s.energy(family, cell2, 0, scene, slew1, load_cap);
        if ((k & 3) == 2) {
          gain -= static_cast<double>(s.switching_weight[scene])
                  * s.switch_power[scene_index] * middle_cap;
        }
      } else {
        gate(family, cell1, spare, k & 1, ap, in_slew, effective, delay, slew);
        energy = s.energy(family, cell1, 0, scene, in_slew, load_cap);
      }
      if ((k & 3) == 2) {
        gain -= static_cast<double>(s.switching_weight[scene])
                * s.switch_power[scene_index] * (in_cap + detour_cap);
        gain -= static_cast<double>(s.internal_weight[scene])
                * s.driver_density[scene_index] * energy;
        const float* leakage
            = s.cell_leakage
              + static_cast<size_t>(family.cell_begin) * t.num_scenes + scene;
        gain -= static_cast<double>(s.leakage_weight[scene])
                * (leakage[cell1 * t.num_scenes]
                   + (pair ? leakage[cell2 * t.num_scenes] : 0.0f));
      }

      float delta[kMaxClasses];
      for (int c = 0; c < classes; c++) {
        delta[c] = driven.delta[c] + elmore - old_elmore + delay
                   + detour_res * load_cap;
      }
      for (int i = 0; i < net.load_count; i++) {
        const int load = t.load(net, i);
        const float pin_slew
            = t.pin_slew[static_cast<size_t>(load) * values + k];
        float value;
        if (moved(load)) {
          if (!s.load_movable[load]) {
            return kInfeasible;
          }
          value
              = this->load(load,
                           k,
                           delta,
                           sumSquares(slew, otherSquare(pin_slew, node_slew)));
        } else {
          value = this->load(
              load,
              k,
              driven.delta,
              sumSquares(driven.slew, otherSquare(pin_slew, old_slew)));
        }
        if (value <= kInfeasible) {
          return kInfeasible;
        }
        gain += value;
      }
    }
    return gain;
  }

  // Remove a gate and reconnect its loads. An inverter also needs one before
  // it, which is removed if it has no other load.
  OPT_HD float remove(int driver) const
  {
    const int values = t.values();
    const int classes = t.num_classes;
    const int inst = s.driver_inst[driver];
    if (inst < 0 || s.inst_kind[inst] == GateKind::kOther
        || !s.isConnected(inst) || !s.net_editable[driver]) {
      return kInfeasible;
    }
    const NetRange& net = t.nets[driver];
    int pin = s.inst_loads[s.inst_load_begin[inst]];
    if (pin < 0) {
      return kInfeasible;
    }
    int up = t.links[pin].driver;
    if (!s.net_editable[up]) {
      return kInfeasible;
    }
    int first = -1;     // inverter before the gate
    bool drop = false;  // the first inverter
    int first_driver = -1;
    const int gate_pin = pin;
    if (s.inst_kind[inst] == GateKind::kInverter) {
      first = s.driver_inst[up];
      if (first < 0 || s.inst_kind[first] != GateKind::kInverter) {
        return kInfeasible;
      }
      first_driver = up;
      drop = t.nets[up].load_count == 1;
      pin = s.inst_loads[s.inst_load_begin[first]];
      if (pin < 0 || t.links[pin].driver < 0) {
        return kInfeasible;
      }
      up = t.links[pin].driver;
      if (!s.net_editable[up]) {
        return kInfeasible;
      }
    }
    const NetRange& up_net = t.nets[up];
    const bool keeps_pin = first >= 0 && !drop;
    const int fanout = net.load_count + up_net.load_count - !keeps_pin;
    if (fanout > kMaxNetLoads
        || !keepsLimit(fanout, up_net.load_count, s.driver_max_fanout[up])) {
      return kInfeasible;
    }
    const size_t pin_node
        = static_cast<size_t>(up_net.node_begin) + t.links[pin].node;
    const float join = net.node_count > 0 && up_net.node_count > 0
                           ? distance(net.node_begin, pin_node)
                           : 0.0f;

    double gain = 0.0;
    for (int k = 0; k < values; k++) {
      const int scene = k >> 2;
      const size_t up_index = static_cast<size_t>(up) * values + k;
      const size_t scene_index = static_cast<size_t>(up) * t.num_scenes + scene;
      const float old_cap = s.loadCap(up, k);
      const float pin_cap = t.pin_cap[static_cast<size_t>(pin) * values + k];
      const float gate_cap
          = s.loadCap(driver, k)
            - t.driver_cap[static_cast<size_t>(driver) * values + k]
            + join * s.unit_cap[scene];
      const float cap_delta = gate_cap - (keeps_pin ? 0.0f : pin_cap);
      if ((k & 3) == 2) {
        if (!keepsLimit(
                old_cap + cap_delta, old_cap, s.driver_max_cap[scene_index])) {
          return kInfeasible;
        }
        const size_t gate_index
            = static_cast<size_t>(driver) * t.num_scenes + scene;
        const float gate_pin_cap
            = t.pin_cap[static_cast<size_t>(gate_pin) * values + k];
        // The first inverter loses its whole load if it is removed.
        const float saved = first < 0 ? 0.0f
                            : drop    ? s.loadCap(first_driver, k)
                                      : gate_pin_cap;
        gain -= static_cast<double>(s.switching_weight[scene])
                * s.switch_power[scene_index]
                * (join * s.unit_cap[scene] - (keeps_pin ? 0.0f : pin_cap)
                   - saved);
        gain += static_cast<double>(s.internal_weight[scene])
                * s.driver_density[gate_index]
                * gateEnergy(inst, driver, scene);
        gain += static_cast<double>(s.leakage_weight[scene])
                * leakage(inst, scene);
        if (drop) {
          gain += static_cast<double>(s.internal_weight[scene])
                  * s.driver_density[static_cast<size_t>(first_driver)
                                         * t.num_scenes
                                     + scene]
                  * gateEnergy(first, first_driver, scene);
          gain += static_cast<double>(s.leakage_weight[scene])
                  * leakage(first, scene);
        }
      }

      const NetTiming driven = drive(up, k, old_cap, old_cap + cap_delta);
      const bool has_node = up_net.node_count > 0;
      const float path_res
          = has_node ? s.path_res[pin_node * t.num_scenes + scene] : 0.0f;
      const float old_elmore
          = has_node
                ? static_cast<float>(t.moments[pin_node * values + k].elmore)
                : 0.0f;
      const float extra
          = path_res * cap_delta + join * s.unit_res[scene] * gate_cap;
      const float old_slew = t.driver_slew[up_index];
      const float pin_slew = sumSquares(
          driven.slew, s.slew_factor * fmaxf(old_elmore + extra, 0.0f));
      const float gate_slew
          = t.driver_slew[static_cast<size_t>(driver) * values + k];
      float delta[kMaxClasses];
      for (int c = 0; c < classes; c++) {
        const float arrival
            = t.pin_arrival[(static_cast<size_t>(pin) * values + k) * classes
                            + c];
        const float gate_arrival
            = t.driver_arrival[(static_cast<size_t>(driver) * values + k)
                                   * classes
                               + c];
        delta[c] = fabsf(arrival) < kNoValue && fabsf(gate_arrival) < kNoValue
                       ? arrival + driven.delta[c] + extra - gate_arrival
                       : 0.0f;
      }
      for (int i = 0; i < net.load_count; i++) {
        const int load = t.load(net, i);
        const float value = this->load(
            load,
            k,
            delta,
            sumSquares(
                pin_slew,
                otherSquare(t.pin_slew[static_cast<size_t>(load) * values + k],
                            gate_slew)));
        if (value <= kInfeasible) {
          return kInfeasible;
        }
        gain += value;
      }
      for (int i = 0; i < up_net.load_count; i++) {
        const int load = t.load(up_net, i);
        if (load == pin && !keeps_pin) {
          continue;
        }
        const float load_res
            = has_node ? s.path_res[(static_cast<size_t>(up_net.node_begin)
                                     + t.links[load].node)
                                        * t.num_scenes
                                    + scene]
                       : 0.0f;
        const float shared = fminf(load_res, path_res) * cap_delta;
        float load_delta[kMaxClasses];
        for (int c = 0; c < classes; c++) {
          load_delta[c] = driven.delta[c] + shared;
        }
        const float value = this->load(
            load,
            k,
            load_delta,
            sumSquares(
                driven.slew,
                otherSquare(t.pin_slew[static_cast<size_t>(load) * values + k],
                            old_slew)
                    + s.slew_factor * fmaxf(shared, 0.0f)));
        if (value <= kInfeasible) {
          return kInfeasible;
        }
        gain += value;
      }
    }
    return gain;
  }

 private:
  OPT_HD float gateEnergy(int inst, int driver, int scene) const
  {
    return s.energy(s.families[s.inst_family[inst]],
                    s.inst_cell[inst],
                    0,
                    scene,
                    s.inputSlew(driver, scene),
                    s.loadCap(driver, 4 * scene + 2));
  }
  OPT_HD float leakage(int inst, int scene) const
  {
    const CellFamily& family = s.families[s.inst_family[inst]];
    return s.inst_leakage[static_cast<size_t>(inst) * t.num_scenes + scene]
           * s.cell_leakage[static_cast<size_t>(family.cell_begin
                                                + s.inst_cell[inst])
                                * t.num_scenes
                            + scene];
  }
};

// Wire resistance from the driver to each node.
struct FindPathRes
{
  OPT_HD static void run(const SizingView& s, int driver, int scene)
  {
    const TimerView& t = s.t;
    const NetRange& net = t.nets[driver];
    const int scenes = t.num_scenes;
    for (int i = 0; i < net.node_count; i++) {
      const size_t node = static_cast<size_t>(net.node_begin) + i;
      s.path_res[node * scenes + scene]
          = i == 0 ? 0.0f
                   : s.path_res[(static_cast<size_t>(net.node_begin)
                                 + t.node_parent[node])
                                    * scenes
                                + scene]
                         + t.node_res[node * scenes + scene];
    }
  }
};

// Split the critical loads from the others at a few slacks. For hold, split off
// violating loads with enough setup slack.
struct SplitLoads
{
  OPT_HD static void run(const SizingView& s, int driver, int)
  {
    constexpr float kSlackSteps[kSplits] = {4e-12f, 12e-12f, 30e-12f};
    const TimerView& t = s.t;
    const NetRange& net = t.nets[driver];
    if (net.node_count == 0 || net.load_count < 2) {
      return;
    }
    float worst = kNoValue;
    for (int i = 0; i < net.load_count; i++) {
      worst = fminf(worst, slack(s, t.load(net, i), true));
    }
    for (int i = 0; i < net.node_count; i++) {
      s.node_splits[static_cast<size_t>(net.node_begin) + i] = 0;
    }
    const int values = t.values();
    for (int j = 0; j < kSplits; j++) {
      const size_t index = (static_cast<size_t>(driver) * kSplits + j) * values;
      for (int k = 0; k < values; k++) {
        s.split_caps[index + k] = 0.0f;
        s.split_loads[index + k] = 0.0f;
      }
    }
    for (int i = 0; i < net.load_count; i++) {
      const int load = t.load(net, i);
      const float setup_slack = slack(s, load, true);
      const bool needs_delay = s.fix_hold && slack(s, load, false) < 0.0f;
      uint8_t bits = 0;
      uint8_t& node = s.node_splits[static_cast<size_t>(net.node_begin)
                                    + t.links[load].node];
      for (int j = 0; j < kSplits; j++) {
        const bool moved
            = s.load_movable[load]
              && (s.fix_hold
                      ? needs_delay && (j == 0 || setup_slack > kSlackSteps[j])
                      : setup_slack - worst > kSlackSteps[j]);
        bits |= moved << j;
        node |= 1 << (2 * j + moved);
        const size_t index
            = (static_cast<size_t>(driver) * kSplits + j) * values;
        for (int k = 0; k < values; k++) {
          (moved ? s.split_loads : s.split_caps)[index + k]
              += t.pin_cap[static_cast<size_t>(load) * values + k];
        }
      }
      s.load_splits[load] = bits;
    }
    const NetEval eval(s);
    for (int i = net.node_count - 1; i > 0; i--) {
      const size_t node = static_cast<size_t>(net.node_begin) + i;
      const size_t parent
          = static_cast<size_t>(net.node_begin) + t.node_parent[node];
      const uint8_t bits = s.node_splits[node];
      s.node_splits[parent] |= bits;
      const float length = eval.distance(node, parent);
      for (int j = 0; j < kSplits; j++) {
        const size_t index
            = (static_cast<size_t>(driver) * kSplits + j) * values;
        for (int k = 0; k < values; k++) {
          const float cap = length * s.unit_cap[k >> 2];
          if (bits >> (2 * j) & 1) {
            s.split_caps[index + k] += cap;
          }
          if (bits >> (2 * j + 1) & 1) {
            s.split_loads[index + k] += cap;
          }
        }
      }
    }
  }

 private:
  OPT_HD static float slack(const SizingView& s, int load, bool is_max)
  {
    const TimerView& t = s.t;
    float worst = kNoValue;
    for (int k = 0; k < t.values(); k++) {
      if (TimingGraph::isMax(k >> 1) != is_max) {
        continue;
      }
      for (int c = 0; c < t.num_classes; c++) {
        const size_t index
            = (static_cast<size_t>(load) * t.values() + k) * t.num_classes + c;
        if (fabsf(t.pin_arrival[index]) < kNoValue
            && fabsf(t.pin_required[index]) < kNoValue) {
          worst = fminf(
              worst,
              s.slack(is_max, t.pin_arrival[index], t.pin_required[index]));
        }
      }
    }
    return worst;
  }
};

struct NetMoveChecks
{
  // Only nets on paths that violate timing get new gates.
  OPT_HD static bool canInsert(const SizingView& s, int driver)
  {
    const TimerView& t = s.t;
    const NetRange& net = t.nets[driver];
    if (!s.net_editable[driver] || net.node_count == 0
        || net.load_count > kMaxNetLoads) {
      return false;
    }
    const int count = t.values() * t.num_classes;
    for (int i = 0; i < count; i++) {
      if (t.driver_arrival_grad[static_cast<size_t>(driver) * count + i]
          != 0.0f) {
        return true;
      }
    }
    return false;
  }
};

struct ScoreInsert
{
  OPT_HD static void run(const SizingView& s, int node, int choice)
  {
    const TimerView& t = s.t;
    const int driver = t.node_driver[node];
    const NetRange& net = t.nets[driver];
    float& gain
        = s.insert_gain[static_cast<size_t>(node) * s.num_choices + choice];
    gain = 0.0f;
    const int index = node - net.node_begin;
    // Skip stale nodes of edited nets.
    if (index < 0 || index >= net.node_count
        || !NetMoveChecks::canInsert(s, driver)) {
      return;
    }
    gain = NetEval(s).insert(driver, index, -1, s.gate_choices[choice], 0.0f);
  }
};

struct ScoreSplit
{
  OPT_HD static void run(const SizingView& s, int driver, int i)
  {
    float& gain
        = s.split_gain[static_cast<size_t>(driver) * kSplits * s.num_choices
                       + i];
    gain = 0.0f;
    const int split = i / s.num_choices;
    const size_t index
        = (static_cast<size_t>(driver) * kSplits + split) * s.t.values();
    if (s.t.nets[driver].load_count < 2 || !NetMoveChecks::canInsert(s, driver)
        || s.split_loads[index] == 0.0f || s.split_caps[index] == 0.0f) {
      return;
    }
    gain = NetEval(s).insert(
        driver, 0, split, s.gate_choices[i % s.num_choices], 0.0f);
  }
};

struct ScoreRemove
{
  OPT_HD static void run(const SizingView& s, int driver, int)
  {
    s.remove_gain[driver] = NetEval(s).remove(driver);
  }
};

// Pick the best move of each net and place new gates on the closest free sites.
// For hold, row is -1 if there are none.
struct PickNetMove
{
  OPT_HD static void run(const SizingView& s, int driver, int)
  {
    NetMove best{0.0f, NetMove::kNone, 0, 0, -1, 0};
    if (NetMoveChecks::canInsert(s, driver)) {
      NetMove unplaced = best;
      int max_width = INT_MAX;
      do {
        best = findBest(s, driver, max_width);
        if (best.kind == NetMove::kNone) {
          best = unplaced;
          break;
        }
        max_width = s.choice_width[best.choice] - 1;
        unplaced = best;
        place(s, driver, best);
        // Hold fixing tries a narrower gate if there is no space.
      } while (best.kind == NetMove::kNone && s.fix_hold);
    }
    if (s.remove_gain[driver] > best.gain) {
      best = {s.remove_gain[driver], NetMove::kRemove, 0, 0, -1, 0};
    }
    s.net_moves[driver] = best;
  }

 private:
  OPT_HD static NetMove findBest(const SizingView& s, int driver, int max_width)
  {
    const NetRange& net = s.t.nets[driver];
    NetMove best{0.0f, NetMove::kNone, 0, 0, -1, 0};
    for (int i = 0; i < net.node_count; i++) {
      for (int j = 0; j < s.num_choices; j++) {
        const float gain
            = s.insert_gain[(static_cast<size_t>(net.node_begin) + i)
                                * s.num_choices
                            + j];
        if (gain > best.gain && s.choice_width[j] <= max_width) {
          best = {gain, NetMove::kInsert, i, j, -1, 0};
        }
      }
    }
    for (int i = 0; i < kSplits * s.num_choices; i++) {
      const float gain
          = s.split_gain[static_cast<size_t>(driver) * kSplits * s.num_choices
                         + i];
      const int choice = i % s.num_choices;
      if (gain > best.gain && s.choice_width[choice] <= max_width) {
        best = {gain, NetMove::kSplit, i / s.num_choices, choice, -1, 0};
      }
    }
    return best;
  }

  OPT_HD static void place(const SizingView& s, int driver, NetMove& best)
  {
    const TimerView& t = s.t;
    const NetRange& net = t.nets[driver];
    const bool split = best.kind == NetMove::kSplit;
    const int node = split ? 0 : best.target;
    const size_t index = static_cast<size_t>(net.node_begin) + node;
    const SiteView::Place place = s.sites.find(s.choice_width[best.choice],
                                               t.node_x[index],
                                               t.node_y[index],
                                               s.max_distance);
    if (place.row >= 0) {
      best.row = place.row;
      best.site = place.site;
      best.gain = NetEval(s).insert(driver,
                                    node,
                                    split ? best.target : -1,
                                    s.gate_choices[best.choice],
                                    place.distance);
    }
    if (place.row < 0 || best.gain <= 0.0f) {
      best = {0.0f, NetMove::kNone, 0, 0, -1, 0};
    }
  }
};

// Free sites to the right of each instance.
struct FindFreeWidth
{
  OPT_HD static void run(const SizingView& s, int inst, int)
  {
    constexpr int kMaxSites = 40;
    const int row = s.inst_row[inst];
    int count = 0;
    if (row >= 0) {
      const int site = s.inst_site[inst] + static_cast<int>(s.inst_width[inst]);
      while (count < kMaxSites && s.sites.isFree(row, site + count, 1)) {
        count++;
      }
    }
    s.inst_free_width[inst] = count;
  }
};

}  // namespace opt
