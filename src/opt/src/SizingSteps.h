// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#pragma once

#include "SiteView.h"
#include "SizingGraph.h"
#include "TimerKernels.h"
#include "TimerSteps.h"

// Score all moves with the gradients of the last update and apply the chosen
// ones.
namespace opt {

constexpr int kMaxClasses = 16;
constexpr float kInfeasible = -1e30f;
constexpr int kSumItems = 256;

// Sites a cell needs beyond its free space.
OPT_HD inline float widthOverflow(float width,
                                  float old_width,
                                  float free_width)
{
  const float extra = width - old_width;
  return extra > free_width ? extra : 0.0f;
}

struct PowerSums
{
  double switching;
  double internal;
  double leakage;
  double slew_violation;
  double cap_violation;
};

// Slew, cap and fanout must stay below the limit, or not get worse.
OPT_HD inline bool keepsLimit(float value, float old_value, float limit)
{
  return value <= fmaxf(old_value, limit);
}

// Slew, cap and fanout.
constexpr int kLimitKinds = 3;

constexpr int kSplits = 3;

// Buffer insertion or removal on the net of a driver.
struct NetMove
{
  enum Kind
  {
    kNone,
    kInsert,  // new gates after a node
    kSplit,   // new gates for the loads that are not critical
    kRemove   // of the driver
  };
  float gain;
  int kind;
  int target;  // node or split
  int choice;  // SizingGraph::gate_choices
  int row;
  int site;
};

// New place of an instance.
struct CellShift
{
  float gain;
  int row;
  int site;
};

struct SizingView
{
  TimerView t;
  int num_drivers;
  int num_insts;

  // Objective weights.
  const float* switching_weight;  // [scene], per watt
  const float* internal_weight;
  const float* leakage_weight;
  const float* guard_weight;  // [ap], per second of an endpoint
  float width_weight;         // per site that does not fit
  float shift_weight;         // per dbu that a netlist cell moves
  // Part of the pin slack that one move may use.
  float slack_share;
  // Hold slack target. More slack has no value.
  bool fix_hold;
  float hold_margin;

  const CellFamily* families;
  const int* slot_models;
  const int* slot_inputs;
  const float* input_caps;
  const int* energy_tables;
  const float* max_caps;
  const SwapPair* swap_pairs;
  const float* cell_leakage;
  const float* cell_width;
  const int* inst_family;
  const int* inst_load_begin;
  const int* inst_driver_begin;
  const int* inst_drivers;
  const float* inst_leakage;
  const GateKind* inst_kind;
  const int* arc_slots;
  const SizingMove* moves;
  const int* move_begin;
  const float* load_max_slew;
  const float* driver_max_slew;
  const int* driver_inst;
  const uint8_t* net_editable;
  const int* driver_max_fanout;
  const uint8_t* load_movable;
  const uint8_t* net_complete;
  const int* first_row;  // [inst], at the start, -1 for new gates
  const int* first_site;

  // New gates.
  const GateChoice* gate_choices;
  const int* choice_width;  // sites
  int num_choices;
  int spare_drivers[2];  // a buffer and an inverter
  int spare_load;
  const float* unit_res;  // [scene], per dbu
  const float* unit_cap;
  float slew_factor;  // of a wire, from elmore
  int max_distance;   // to the free sites
  SiteView sites;

  // State.
  int* inst_cell;
  int* inst_loads;
  float* driver_max_cap;
  TimingArcData* arcs;
  int* fanout_arcs;
  float* switch_power;
  float* driver_density;
  float* inst_width;       // sites that it can use
  float* inst_free_width;  // after them
  int* inst_row;
  int* inst_site;

  float* table_slew;  // [driver][k], merged table slews of the current cells
  float* slew_room;   // [driver][scene], worst slew limit margin of the loads
  float* move_gain;   // [move]
  float* best_gain;   // [inst]
  int* best_choice;   // [inst]
  SizingMove* applied;
  PowerSums* sums;    // [chunk][scene]
  float* violations;  // [driver][scene][kind], relative to the limits
  float* net_slacks;  // [driver][scene][hold, setup]

  float* path_res;       // [node][scene]
  uint8_t* node_splits;  // [node], loads of both sides behind it
  uint8_t* load_splits;  // [load], side of each split
  float* split_caps;     // [driver][split][k], what stays on the net
  float* split_loads;    // [driver][split][k], what moves
  float* insert_gain;    // [node][choice]
  float* split_gain;     // [driver][split][choice]
  float* remove_gain;    // [driver]
  NetMove* net_moves;    // [driver]
  CellShift* shifts;     // [inst]

  OPT_HD float slack(bool is_max, float arrival, float required) const
  {
    return is_max ? required - arrival
                  : arrival - required - (fix_hold ? hold_margin : 0.0f);
  }
  // Part of an arrival change that still helps.
  OPT_HD float usefulDelta(bool is_max, float slack, float delta) const
  {
    return fix_hold && !is_max ? fminf(delta, fmaxf(-slack, 0.0f)) : delta;
  }
  // Unused spare gates and removed gates have no input net.
  OPT_HD bool isConnected(int inst) const
  {
    if (inst_kind[inst] == GateKind::kOther) {
      return true;
    }
    const int load = inst_loads[inst_load_begin[inst]];
    return load < 0 || t.links[load].driver >= 0;
  }
  OPT_HD float loadCap(int driver, int k) const
  {
    const PiModel& pi
        = t.pi_models[static_cast<size_t>(driver) * t.values() + k];
    return pi.c1 + pi.c2;
  }
  OPT_HD float inputCap(const CellFamily& family,
                        int cell,
                        int input,
                        int k) const
  {
    return input_caps[(static_cast<size_t>(family.cap_begin)
                       + cell * family.num_inputs + input)
                          * t.values()
                      + k];
  }
  // Check if a net can take more load. k must be max rise.
  OPT_HD bool canAddLoad(int driver, int k, float cap) const
  {
    if (cap <= 0.0f) {
      return true;
    }
    const size_t index = static_cast<size_t>(driver) * t.num_scenes + (k >> 2);
    const float old_cap = loadCap(driver, k);
    if (!keepsLimit(old_cap + cap, old_cap, driver_max_cap[index])) {
      return false;
    }
    const float* slews
        = t.driver_slew + static_cast<size_t>(driver) * t.values() + k;
    return fmaxf(slews[0], slews[1]) * cap <= slew_room[index] * old_cap;
  }
  OPT_HD float driverSlew(int driver, int scene) const
  {
    const float* slews = t.driver_slew
                         + static_cast<size_t>(driver) * t.values() + 4 * scene
                         + 2;
    return fmaxf(slews[0], slews[1]);
  }
  OPT_HD float driverSlewRoom(int driver, int scene) const
  {
    return driver_max_slew[static_cast<size_t>(driver) * t.num_scenes + scene]
           - driverSlew(driver, scene);
  }
  // Internal energy per output transition.
  OPT_HD float energy(const CellFamily& family,
                      int cell,
                      int output,
                      int scene,
                      float slew,
                      float cap) const
  {
    const int table = energy_tables[(static_cast<size_t>(family.out_begin)
                                     + cell * family.num_outputs + output)
                                        * t.num_scenes
                                    + scene];
    return table < 0 ? 0.0f : lookup(t.tables[table], t.table_data, slew, cap);
  }
  // Input slew for the energy tables.
  OPT_HD float inputSlew(int driver, int scene) const
  {
    const int begin = t.arc_begin[driver];
    const int end = t.arc_begin[driver + 1];
    float sum = 0.0f;
    for (int a = begin; a < end; a++) {
      const TimingArcData& arc = t.arcs[a];
      sum += t.pin_slew[static_cast<size_t>(arc.from_pin) * t.values()
                        + 2 * (2 * scene + 1) + arc.from_rf];
    }
    return end > begin ? sum / (end - begin) : 0.0f;
  }
};

// Table slews and slew margins of the current cells.
struct PrepareDriver
{
  OPT_HD static void run(const SizingView& s, int driver, int k)
  {
    const TimerView& t = s.t;
    const int ap = k >> 1;
    const bool is_max = TimingGraph::isMax(ap);
    float slew = initValue(is_max);
    for (int a = t.arc_begin[driver]; a < t.arc_begin[driver + 1]; a++) {
      const TimingArcData& arc = t.arcs[a];
      if (arc.to_rf == (k & 1) && (arc.slew_aps >> ap & 1)) {
        const float in_slew
            = t.pin_slew[static_cast<size_t>(arc.from_pin) * t.values() + 2 * ap
                         + arc.from_rf];
        slew = merge(
            is_max,
            t.gateTables(arc, ap).slew(
                in_slew,
                static_cast<float>(
                    t.solutions[static_cast<size_t>(a) * t.num_aps + ap].ceff)),
            slew);
      }
    }
    s.table_slew[static_cast<size_t>(driver) * t.values() + k] = slew;
    if ((k & 3) != 2) {
      return;
    }
    const int scene = k >> 2;
    // Slew thresholds can differ between libraries.
    float room = s.driverSlewRoom(driver, scene);
    const NetRange& net = t.nets[driver];
    for (int i = 0; i < net.load_count; i++) {
      const int load = t.load(net, i);
      const float* slews
          = t.pin_slew + static_cast<size_t>(load) * t.values() + k;
      const float limit
          = s.load_max_slew[static_cast<size_t>(load) * t.num_scenes + scene];
      room = fminf(room, limit - fmaxf(slews[0], slews[1]));
    }
    s.slew_room[static_cast<size_t>(driver) * t.num_scenes + scene] = room;
  }
};

struct ScoreMove
{
  // Objective change when a driver arrival changes by delta. Gradients do not
  // see paths that meet timing, so charge for using more than the slack share.
  OPT_HD static float arrivalGain(const SizingView& s,
                                  bool is_max,
                                  float grad,
                                  float guard,
                                  float slack,
                                  float delta)
  {
    const float worse = is_max ? delta : -delta;
    const float gain = grad * s.usefulDelta(is_max, slack, delta);
    if (worse <= 0.0f) {
      return gain;
    }
    const float excess = worse - s.slack_share * fmaxf(slack, 0.0f);
    return excess > 0.0f ? fminf(gain, -guard * excess) : gain;
  }

  OPT_HD static void run(const SizingView& s, int move, int)
  {
    s.move_gain[move] = findGain(s, s.moves[move]);
  }

  OPT_HD static float findGain(const SizingView& s, const SizingMove& move)
  {
    const TimerView& t = s.t;
    const int inst = move.inst;
    const CellFamily& family = s.families[s.inst_family[inst]];
    const int old_cell = s.inst_cell[inst];
    const int cell = move.choice >= 0 ? move.choice : old_cell;
    if (move.choice == old_cell) {
      return 0.0f;
    }
    const int* loads = s.inst_loads + s.inst_load_begin[inst];
    if (!s.isConnected(inst)) {
      return kInfeasible;
    }
    int swap1 = -1;
    int swap2 = -1;
    if (move.choice < 0) {
      const SwapPair& pair = s.swap_pairs[family.pair_begin - move.choice - 1];
      swap1 = pair.input1;
      swap2 = pair.input2;
    }
    auto new_input = [&](int input) {
      return input == swap1 ? swap2 : input == swap2 ? swap1 : input;
    };

    double gain = 0.0;
    for (int out = 0; out < family.num_outputs; out++) {
      const int driver = s.inst_drivers[s.inst_driver_begin[inst] + out];
      if (driver < 0) {
        continue;
      }
      const float driver_gain
          = findDriverGain(s, family, cell, out, driver, loads, new_input);
      if (driver_gain <= kInfeasible) {
        return kInfeasible;
      }
      gain += driver_gain;
      if (cell != old_cell) {
        for (int scene = 0; scene < t.num_scenes; scene++) {
          const float slew = s.inputSlew(driver, scene);
          const float cap = s.loadCap(driver, 4 * scene + 2);
          gain -= static_cast<double>(s.internal_weight[scene])
                  * s.driver_density[static_cast<size_t>(driver) * t.num_scenes
                                     + scene]
                  * (s.energy(family, cell, out, scene, slew, cap)
                     - s.energy(family, old_cell, out, scene, slew, cap));
        }
      }
    }

    for (int input = 0; input < family.num_inputs; input++) {
      const int load = loads[input];
      if (load < 0) {
        continue;
      }
      const int to = new_input(input);
      if (cell == old_cell && to == input) {
        continue;
      }
      const int driver = t.links[load].driver;
      for (int k = 0; k < t.values(); k++) {
        const float delta = s.inputCap(family, cell, to, k)
                            - s.inputCap(family, old_cell, input, k);
        gain += static_cast<double>(
                    t.pin_cap_grad[static_cast<size_t>(load) * t.values() + k])
                * delta;
        if ((k & 3) == 2) {
          const size_t index
              = static_cast<size_t>(driver) * t.num_scenes + (k >> 2);
          gain -= static_cast<double>(s.switching_weight[k >> 2])
                  * s.switch_power[index] * delta;
          if (!s.canAddLoad(driver, k, delta)) {
            return kInfeasible;
          }
        }
      }
    }

    if (cell != old_cell) {
      for (int scene = 0; scene < t.num_scenes; scene++) {
        const float* leakage
            = s.cell_leakage
              + static_cast<size_t>(family.cell_begin) * t.num_scenes;
        gain -= static_cast<double>(s.leakage_weight[scene])
                * s.inst_leakage[static_cast<size_t>(inst) * t.num_scenes
                                 + scene]
                * (leakage[cell * t.num_scenes + scene]
                   - leakage[old_cell * t.num_scenes + scene]);
      }
      const float* widths = s.cell_width + family.cell_begin;
      gain -= s.width_weight
              * (widthOverflow(
                     widths[cell], s.inst_width[inst], s.inst_free_width[inst])
                 - widthOverflow(widths[old_cell],
                                 s.inst_width[inst],
                                 s.inst_free_width[inst]));
    }
    return gain;
  }

  template <class Input>
  OPT_HD static float findDriverGain(const SizingView& s,
                                     const CellFamily& family,
                                     int cell,
                                     int out,
                                     int driver,
                                     const int* loads,
                                     const Input& new_input)
  {
    const TimerView& t = s.t;
    const int values = t.values();
    const int classes = t.num_classes;
    double gain = 0.0;
    for (int k = 0; k < values; k++) {
      const int ap = k >> 1;
      const int scene = k >> 2;
      const bool is_max = TimingGraph::isMax(ap);
      const size_t index = static_cast<size_t>(driver) * values + k;
      const size_t scene_index
          = static_cast<size_t>(driver) * t.num_scenes + scene;
      if ((k & 3) == 2) {
        const float max_cap = s.max_caps[(static_cast<size_t>(family.out_begin)
                                          + cell * family.num_outputs + out)
                                             * t.num_scenes
                                         + scene];
        if (max_cap < s.driver_max_cap[scene_index]
            && s.loadCap(driver, k) > max_cap) {
          return kInfeasible;
        }
      }

      float slew = initValue(is_max);
      float arrivals[kMaxClasses];
      for (int c = 0; c < classes; c++) {
        arrivals[c] = initValue(is_max);
      }
      for (int a = t.arc_begin[driver]; a < t.arc_begin[driver + 1]; a++) {
        const TimingArcData& arc = t.arcs[a];
        if (arc.to_rf != (k & 1) || !(arc.slew_aps >> ap & 1)) {
          continue;
        }
        const int slot = s.arc_slots[a];
        const int input = s.slot_inputs[family.slot_begin + slot];
        const int from = input >= 0 && new_input(input) != input
                             ? loads[new_input(input)]
                             : arc.from_pin;
        const GateTables tables{
            t.tables,
            t.table_data,
            t.models[s.slot_models[family.model_begin + cell * family.num_slots
                                   + slot]
                     + ap]};
        const size_t from_index
            = static_cast<size_t>(from) * values + 2 * ap + arc.from_rf;
        const float in_slew = t.pin_slew[from_index];
        const float ceff
            = t.solutions[static_cast<size_t>(a) * t.num_aps + ap].ceff;
        slew = merge(is_max, tables.slew(in_slew, ceff), slew);
        if (arc.arrival_aps >> ap & 1) {
          const float delay = tables.delay(in_slew, ceff);
          for (int c = 0; c < classes; c++) {
            const float arrival = t.pin_arrival[from_index * classes + c];
            if (fabsf(arrival) < kNoValue) {
              arrivals[c] = merge(is_max, arrival + delay, arrivals[c]);
            }
          }
        }
      }

      if (fabsf(slew) >= kNoValue) {
        continue;
      }
      const float slew_delta = slew - s.table_slew[index];
      if (is_max && slew_delta > 0.0f
          && slew_delta > 0.5f * s.slew_room[scene_index]) {
        return kInfeasible;
      }
      gain += static_cast<double>(t.driver_slew_grad[index]) * slew_delta;
      for (int c = 0; c < classes; c++) {
        const size_t class_index = index * classes + c;
        const float old_arrival = t.driver_arrival[class_index];
        if (fabsf(old_arrival) >= kNoValue || fabsf(arrivals[c]) >= kNoValue) {
          continue;
        }
        const float required = t.driver_required[class_index];
        const float slack = s.slack(is_max, old_arrival, required);
        // A slower slew also uses slack of the next cells.
        constexpr float kSlewDelay = 0.3f;
        const float delta = arrivals[c] - old_arrival;
        gain += arrivalGain(s,
                            is_max,
                            t.driver_arrival_grad[class_index],
                            s.guard_weight[ap],
                            slack - kSlewDelay * fabsf(slew_delta),
                            delta);
      }
    }
    return gain;
  }
};

struct PickMove
{
  OPT_HD static void run(const SizingView& s, int inst, int)
  {
    float best = 0.0f;
    int choice = s.inst_cell[inst];
    for (int move = s.move_begin[inst]; move < s.move_begin[inst + 1]; move++) {
      if (s.move_gain[move] > best) {
        best = s.move_gain[move];
        choice = s.moves[move].choice;
      }
    }
    s.best_gain[inst] = best;
    s.best_choice[inst] = choice;
  }
};

struct ApplyMove
{
  OPT_HD static void run(const SizingView& s, int i, int)
  {
    const TimerView& t = s.t;
    const SizingMove move = s.applied[i];
    const CellFamily& family = s.families[s.inst_family[move.inst]];
    int* loads = s.inst_loads + s.inst_load_begin[move.inst];
    if (move.choice >= 0) {
      s.inst_cell[move.inst] = move.choice;
    } else {
      const SwapPair& pair = s.swap_pairs[family.pair_begin - move.choice - 1];
      const int load1 = loads[pair.input1];
      const int load2 = loads[pair.input2];
      loads[pair.input1] = load2;
      loads[pair.input2] = load1;
      const int begin1 = t.fanout_begin[load1];
      const int begin2 = t.fanout_begin[load2];
      const int count = t.fanout_begin[load1 + 1] - begin1;
      for (int j = 0; j < count; j++) {
        const int arc = s.fanout_arcs[begin1 + j];
        s.fanout_arcs[begin1 + j] = s.fanout_arcs[begin2 + j];
        s.fanout_arcs[begin2 + j] = arc;
      }
    }

    const int cell = s.inst_cell[move.inst];
    for (int input = 0; input < family.num_inputs; input++) {
      if (loads[input] >= 0) {
        for (int k = 0; k < t.values(); k++) {
          t.pin_cap[static_cast<size_t>(loads[input]) * t.values() + k]
              = s.inputCap(family, cell, input, k);
        }
      }
    }
    for (int out = 0; out < family.num_outputs; out++) {
      const int driver = s.inst_drivers[s.inst_driver_begin[move.inst] + out];
      if (driver < 0) {
        continue;
      }
      for (int a = t.arc_begin[driver]; a < t.arc_begin[driver + 1]; a++) {
        const int slot = s.arc_slots[a];
        const int input = s.slot_inputs[family.slot_begin + slot];
        s.arcs[a].model = s.slot_models[family.model_begin
                                        + cell * family.num_slots + slot];
        if (input >= 0 && loads[input] >= 0) {
          s.arcs[a].from_pin = loads[input];
        }
      }
      for (int scene = 0; scene < t.num_scenes; scene++) {
        s.driver_max_cap[static_cast<size_t>(driver) * t.num_scenes + scene]
            = s.max_caps[(static_cast<size_t>(family.out_begin)
                          + cell * family.num_outputs + out)
                             * t.num_scenes
                         + scene];
      }
    }
  }
};

// Slew, cap and fanout violations of a net.
struct FindViolations
{
  OPT_HD static void run(const SizingView& s, int driver, int scene)
  {
    // Ignore rounding errors.
    constexpr float kNoise = 1e-4f;
    const TimerView& t = s.t;
    const NetRange& net = t.nets[driver];
    const int k = 4 * scene + 2;
    const size_t index = static_cast<size_t>(driver) * t.num_scenes + scene;
    auto over = [&](float value, float limit) {
      return fmaxf(value / limit - 1.0f - kNoise, 0.0f);
    };
    float slew = net.load_count > 0 ? over(s.driverSlew(driver, scene),
                                           s.driver_max_slew[index])
                                    : 0.0f;
    for (int i = 0; i < net.load_count; i++) {
      const int load = t.load(net, i);
      const float* slews
          = t.pin_slew + static_cast<size_t>(load) * t.values() + k;
      slew += over(
          fmaxf(slews[0], slews[1]),
          s.load_max_slew[static_cast<size_t>(load) * t.num_scenes + scene]);
    }
    float* violations = s.violations + index * kLimitKinds;
    violations[0] = slew;
    violations[1] = net.load_count > 0
                        ? over(s.loadCap(driver, k), s.driver_max_cap[index])
                        : 0.0f;
    violations[2] = over(net.load_count, s.driver_max_fanout[driver]);
  }
};

// Worst slacks at a driver.
struct FindNetSlacks
{
  OPT_HD static void run(const SizingView& s, int driver, int ap)
  {
    const TimerView& t = s.t;
    const bool is_max = TimingGraph::isMax(ap);
    float worst = kNoValue;
    for (int i = 0; i < 2 * t.num_classes; i++) {
      const size_t index
          = (static_cast<size_t>(driver) * t.values() + 2 * ap) * t.num_classes
            + i;
      const float arrival = t.driver_arrival[index];
      const float required = t.driver_required[index];
      if (fabsf(arrival) < kNoValue && fabsf(required) < kNoValue) {
        worst = fminf(worst, s.slack(is_max, arrival, required));
      }
    }
    s.net_slacks[static_cast<size_t>(driver) * t.num_aps + ap] = worst;
  }
};

// Power and violations of a chunk of drivers and instances.
struct SumPower
{
  OPT_HD static void run(const SizingView& s, int chunk, int scene)
  {
    const TimerView& t = s.t;
    PowerSums sums{0.0, 0.0, 0.0, 0.0, 0.0};
    const int k = 4 * scene + 2;
    const int num_drivers = s.num_drivers;
    const int num_insts = s.num_insts;
    const int begin = chunk * kSumItems;
    for (int driver = begin; driver < begin + kSumItems && driver < num_drivers;
         driver++) {
      const size_t index = static_cast<size_t>(driver) * t.num_scenes + scene;
      const float cap = s.loadCap(driver, k);
      sums.switching += static_cast<double>(s.switch_power[index]) * cap;
      sums.cap_violation += fmaxf(cap - s.driver_max_cap[index], 0.0f);
      const NetRange& net = t.nets[driver];
      if (net.load_count > 0) {
        sums.slew_violation += fmaxf(-s.driverSlewRoom(driver, scene), 0.0f);
      }
      for (int i = 0; i < net.load_count; i++) {
        const int load = t.load(net, i);
        const float* slews
            = t.pin_slew + static_cast<size_t>(load) * t.values() + k;
        sums.slew_violation += fmaxf(
            fmaxf(slews[0], slews[1])
                - s.load_max_slew[static_cast<size_t>(load) * t.num_scenes
                                  + scene],
            0.0f);
      }
    }
    for (int inst = begin; inst < begin + kSumItems && inst < num_insts;
         inst++) {
      if (!s.isConnected(inst)) {
        continue;
      }
      const CellFamily& family = s.families[s.inst_family[inst]];
      const int cell = s.inst_cell[inst];
      sums.leakage
          += static_cast<double>(
                 s.inst_leakage[static_cast<size_t>(inst) * t.num_scenes
                                + scene])
             * s.cell_leakage[static_cast<size_t>(family.cell_begin + cell)
                                  * t.num_scenes
                              + scene];
      for (int out = 0; out < family.num_outputs; out++) {
        const int driver = s.inst_drivers[s.inst_driver_begin[inst] + out];
        if (driver >= 0) {
          sums.internal
              += static_cast<double>(
                     s.driver_density[static_cast<size_t>(driver) * t.num_scenes
                                      + scene])
                 * s.energy(family,
                            cell,
                            out,
                            scene,
                            s.inputSlew(driver, scene),
                            s.loadCap(driver, k));
        }
      }
    }
    s.sums[static_cast<size_t>(chunk) * t.num_scenes + scene] = sums;
  }
};

}  // namespace opt
