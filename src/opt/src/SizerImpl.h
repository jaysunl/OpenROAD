// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#pragma once

#include <algorithm>
#include <utility>
#include <vector>

#include "NetSteps.h"
#include "ShiftSteps.h"
#include "SiteView.h"
#include "Sizer.h"
#include "SizingGraph.h"
#include "SizingSteps.h"
#include "TimerImpl.h"
#include "TimingGraph.h"

namespace opt {

template <class Backend>
class SizerImpl : public TimerImpl<Backend, Sizer>
{
  using Base = TimerImpl<Backend, Sizer>;
  using Base::backend_;
  using Base::graph_;
  using Base::num_nodes_;
  using Base::scatter;
  using Base::sizing_;
  using Base::used_nodes_;
  using Base::view_;

 public:
  template <class... Args>
  SizerImpl(const TimingGraph& graph, const SizingGraph& sizing, Args&&... args)
      : Base(graph, sizing, std::forward<Args>(args)...)
  {
    SizingView& s = s_;
    s.num_drivers = graph.num_drivers;
    s.num_insts = sizing.num_insts;
    s.slack_share = 0.3f;
    s.families = backend_.input(sizing.families);
    s.slot_models = backend_.input(sizing.slot_models);
    s.slot_inputs = backend_.input(sizing.slot_inputs);
    s.input_caps = backend_.input(sizing.input_caps);
    s.energy_tables = backend_.input(sizing.energy_tables);
    s.max_caps = backend_.input(sizing.max_caps);
    s.swap_pairs = backend_.input(sizing.swap_pairs);
    s.cell_leakage = backend_.input(sizing.cell_leakage);
    s.cell_width = backend_.input(sizing.cell_width);
    s.inst_family = backend_.input(sizing.inst_family);
    s.inst_load_begin = backend_.input(sizing.inst_load_begin);
    s.inst_driver_begin = backend_.input(sizing.inst_driver_begin);
    s.inst_drivers = backend_.input(sizing.inst_drivers);
    s.inst_leakage = backend_.input(sizing.inst_leakage);
    s.inst_kind = backend_.input(sizing.inst_kind);
    s.arc_slots = backend_.input(sizing.arc_slots);
    s.moves = backend_.input(sizing.moves);
    s.move_begin = backend_.input(sizing.move_begin);
    s.load_max_slew = backend_.input(sizing.load_max_slew);
    s.driver_max_slew = backend_.input(sizing.driver_max_slew);
    s.driver_inst = backend_.input(sizing.driver_inst);
    s.net_editable = backend_.input(sizing.net_editable);
    s.driver_max_fanout = backend_.input(sizing.driver_max_fanout);
    s.load_movable = backend_.input(sizing.load_movable);
    s.net_complete = backend_.input(sizing.net_complete);
    s.gate_choices = backend_.input(sizing.gate_choices);
    s.choice_width = backend_.input(sizing.choice_width);
    s.num_choices = sizing.num_setup_choices;
    s.spare_drivers[0] = graph.numNetlistDrivers();
    s.spare_drivers[1] = s.spare_drivers[0] + sizing.num_spare_buffers;
    s.spare_load = graph.numNetlistLoads();
    s.slew_factor = sizing.slew_factor;

    const int scenes = graph.num_scenes;
    chunks_
        = (std::max(s.num_drivers, s.num_insts) + kSumItems - 1) / kSumItems;
    copy(s.inst_cell, sizing.inst_cell);
    copy(s.inst_loads, sizing.inst_loads);
    copy(s.driver_max_cap, sizing.driver_max_cap);
    copy(s.switch_power, sizing.switch_power);
    copy(s.driver_density, sizing.driver_density);
    backend_.allocate(s.inst_width, s.num_insts);
    backend_.allocate(s.inst_free_width, s.num_insts);
    copy(s.inst_row, std::vector<int>(s.num_insts, -1));
    backend_.allocate(s.inst_site, s.num_insts);
    copy(s.arcs, graph.arcs);
    copy(s.fanout_arcs, graph.fanout_arcs);
    view_.arcs = s.arcs;
    view_.fanout_arcs = s.fanout_arcs;
    backend_.allocate(
        s.table_slew,
        static_cast<size_t>(s.num_drivers) * graph.valuesPerPin());
    backend_.allocate(s.slew_room, static_cast<size_t>(s.num_drivers) * scenes);
    backend_.allocate(s.move_gain, sizing.moves.size());
    backend_.allocate(s.best_gain, s.num_insts);
    backend_.allocate(s.best_choice, s.num_insts);
    backend_.allocate(s.applied, s.num_insts);
    backend_.allocate(s.sums, static_cast<size_t>(chunks_) * scenes);
    backend_.allocate(
        s.violations,
        static_cast<size_t>(s.num_drivers) * scenes * kLimitKinds);
    backend_.allocate(switching_weight_, scenes);
    backend_.allocate(internal_weight_, scenes);
    backend_.allocate(leakage_weight_, scenes);
    backend_.allocate(guard_weight_, graph.num_aps);
    backend_.allocate(slew_weight_, scenes);
    backend_.allocate(cap_weight_, scenes);
    view_.load_max_slew = s.load_max_slew;
    view_.driver_max_cap = s.driver_max_cap;
    view_.slew_weight = slew_weight_;
    view_.cap_weight = cap_weight_;
    s.switching_weight = switching_weight_;
    s.internal_weight = internal_weight_;
    s.leakage_weight = leakage_weight_;
    s.guard_weight = guard_weight_;
    backend_.allocate(s.shifts, s.num_insts);
    backend_.allocate(s.net_slacks,
                      static_cast<size_t>(s.num_drivers) * graph.num_aps);
    if (graph.num_spares > 0) {
      const size_t splits = static_cast<size_t>(s.num_drivers) * kSplits;
      const int values = graph.valuesPerPin();
      backend_.allocate(s.path_res, num_nodes_ * scenes);
      backend_.allocate(s.node_splits, num_nodes_);
      backend_.allocate(s.load_splits, graph.num_loads);
      backend_.allocate(s.split_caps, splits * values);
      backend_.allocate(s.split_loads, splits * values);
      backend_.allocate(s.insert_gain, num_nodes_ * s.num_choices);
      backend_.allocate(s.split_gain, splits * s.num_choices);
      backend_.allocate(s.remove_gain, s.num_drivers);
      backend_.allocate(s.net_moves, s.num_drivers);
    }
  }

  void setWeights(const SizerWeights& weights) override
  {
    backend_.write(switching_weight_, weights.switching);
    backend_.write(internal_weight_, weights.internal);
    backend_.write(leakage_weight_, weights.leakage);
    backend_.write(guard_weight_, weights.guard);
    backend_.write(slew_weight_, weights.slew);
    backend_.write(cap_weight_, weights.cap);
    s_.width_weight = weights.width;
    s_.shift_weight = weights.shift;
  }
  void setSlackShare(float share) override { s_.slack_share = share; }
  void fixHold(float margin, int max_distance) override
  {
    s_.max_distance = max_distance;
    s_.fix_hold = true;
    s_.hold_margin = margin;
  }
  // Hold has at most as many choices as setup, so the gains fit.
  void setGateChoices(int first, int count) override
  {
    s_.gate_choices += first - first_choice_;
    s_.choice_width += first - first_choice_;
    s_.num_choices = count;
    first_choice_ = first;
  }

  void findMoves(std::vector<float>& gains, std::vector<int>& choices) override
  {
    run<FindFreeWidth>(s_.num_insts, 1);
    run<PrepareDriver>(s_.num_drivers, graph_.valuesPerPin());
    run<ScoreMove>(sizing_.moves.size(), 1);
    run<PickMove>(s_.num_insts, 1);
    gains = backend_.read(s_.best_gain, s_.num_insts);
    choices = backend_.read(s_.best_choice, s_.num_insts);
  }

  void setWires(const WireData& wires) override
  {
    s_.unit_res = keep(wires.res);
    s_.unit_cap = keep(wires.cap);
    s_.max_distance = wires.max_distance;
  }

  std::vector<NetMove> findNetMoves() override
  {
    run<FindPathRes>(s_.num_drivers, graph_.num_scenes);
    run<SplitLoads>(s_.num_drivers, 1);
    run<ScoreInsert>(used_nodes_, s_.num_choices);
    run<ScoreSplit>(s_.num_drivers, kSplits * s_.num_choices);
    run<ScoreRemove>(s_.num_drivers, 1);
    run<PickNetMove>(s_.num_drivers, 1);
    return backend_.read(s_.net_moves, s_.num_drivers);
  }
  std::vector<uint8_t> loadSplits() override
  {
    return backend_.read(s_.load_splits, graph_.num_loads);
  }

  std::vector<CellShift> findShifts() override
  {
    run<PrepareDriver>(s_.num_drivers, graph_.valuesPerPin());
    run<ScoreShift>(s_.num_insts, 1);
    return backend_.read(s_.shifts, s_.num_insts);
  }

  void setFirstPlaces(const std::vector<int>& rows,
                      const std::vector<int>& sites) override
  {
    s_.first_row = keep(rows);
    s_.first_site = keep(sites);
  }
  void setSites(const SiteView& sites) override
  {
    s_.sites = sites;
    s_.sites.row_y
        = keep(std::vector<int>(sites.row_y, sites.row_y + sites.num_rows));
    const size_t count = static_cast<size_t>(sites.num_rows) * sites.num_sites;
    copy(used_, std::vector<uint8_t>(sites.used, sites.used + count));
    s_.sites.used = used_;
  }
  void place(const PlacePatch& patch) override
  {
    scatter(s_.inst_row, patch.insts, patch.rows, 1);
    scatter(s_.inst_site, patch.insts, patch.sites, 1);
    scatter(s_.inst_width, patch.insts, patch.widths, 1);
    scatter(used_, patch.grid, patch.used, 1);
  }
  void setActivity(const std::vector<int>& drivers,
                   const std::vector<float>& switch_power,
                   const std::vector<float>& density) override
  {
    scatter(s_.switch_power, drivers, switch_power, graph_.num_scenes);
    scatter(s_.driver_density, drivers, density, graph_.num_scenes);
  }

  void applyMoves(const std::vector<SizingMove>& moves) override
  {
    backend_.write(s_.applied, moves);
    run<ApplyMove>(moves.size(), 1);
  }

  std::vector<PowerSums> power() override
  {
    const int scenes = graph_.num_scenes;
    run<SumPower>(chunks_, scenes);
    const std::vector<PowerSums> sums
        = backend_.read(s_.sums, static_cast<size_t>(chunks_) * scenes);
    std::vector<PowerSums> total(scenes);
    for (size_t i = 0; i < sums.size(); i++) {
      PowerSums& t = total[i % scenes];
      t.switching += sums[i].switching;
      t.internal += sums[i].internal;
      t.leakage += sums[i].leakage;
      t.slew_violation += sums[i].slew_violation;
      t.cap_violation += sums[i].cap_violation;
    }
    return total;
  }
  std::vector<float> violations() override
  {
    const int scenes = graph_.num_scenes;
    run<FindViolations>(s_.num_drivers, scenes);
    return backend_.read(
        s_.violations,
        static_cast<size_t>(s_.num_drivers) * scenes * kLimitKinds);
  }
  std::vector<float> netSlacks() override
  {
    run<FindNetSlacks>(s_.num_drivers, graph_.num_aps);
    return backend_.read(s_.net_slacks,
                         static_cast<size_t>(s_.num_drivers) * graph_.num_aps);
  }

 private:
  template <class T>
  void copy(T*& to, const std::vector<T>& from)
  {
    backend_.allocate(to, from.size());
    backend_.write(to, from);
  }

  template <class T>
  const T* keep(const std::vector<T>& from)
  {
    T* to;
    copy(to, from);
    return to;
  }

  template <class Step>
  void run(int count, int inner)
  {
    s_.t = view_;
    if (count > 0) {
      backend_.template run<Step>(s_, 0, count, inner);
    }
  }

  SizingView s_{};
  int chunks_;
  uint8_t* used_ = nullptr;
  int first_choice_ = 0;
  float* switching_weight_;
  float* internal_weight_;
  float* leakage_weight_;
  float* guard_weight_;
  float* slew_weight_;
  float* cap_weight_;
};

}  // namespace opt
