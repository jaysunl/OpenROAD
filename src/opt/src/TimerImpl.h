// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#pragma once

#include <algorithm>
#include <cstddef>
#include <vector>

#include "GraphPatch.h"
#include "SizingGraph.h"
#include "Timer.h"
#include "TimerSteps.h"
#include "TimingGraph.h"

namespace opt {

// Run the timing steps on a backend, which owns the memory and the loops.
template <class Backend, class Interface = Timer>
class TimerImpl : public Interface
{
 public:
  template <class... Args>
  explicit TimerImpl(const TimingGraph& graph, Args&&... args)
      : Interface(graph), backend_(args...)
  {
    init(graph);
  }
  template <class... Args>
  TimerImpl(const TimingGraph& graph, const SizingGraph& sizing, Args&&... args)
      : Interface(graph, sizing), backend_(args...)
  {
    init(graph);
  }

  void update() override
  {
    const int values = graph_.valuesPerPin();
    const int aps = graph_.num_aps;
    run<ReduceNet>(0, graph_.num_drivers, values);
    auto edited = levels_.begin();
    for (int level = 0; level + 1 < static_cast<int>(graph_.level_begin.size());
         level++) {
      const int begin = graph_.level_begin[level];
      const int end = graph_.level_begin[level + 1];
      run<SolveArc>(graph_.arc_begin[begin], graph_.arc_begin[end], aps);
      run<MergeDriver>(begin, end, values);
      const int load_begin = graph_.load_begin[begin];
      const int load_end = graph_.load_begin[end];
      run<SolveWire>(
          graph_.wire_begin[load_begin], graph_.wire_begin[load_end], aps);
      run<FirstNet<PropagateLoad>>(load_begin, load_end, values);
      for (; edited != levels_.end() && edited->level == level; ++edited) {
        run<Listed<SolveArc>>(edited->arcs, aps);
        run<Listed<MergeDriver>>(edited->drivers, values);
        run<Listed<SolveWire>>(edited->wires, aps);
        run<Listed<PropagateLoad>>(edited->loads, values);
      }
    }
    run<FindEndSlack>(0, graph_.ends.size(), 1);
  }

  void findGradients(const std::vector<float>& endpoint_weights) override
  {
    allocateGradients();
    backend_.write(view_.endpoint_weight, endpoint_weights);
    const int values = graph_.valuesPerPin();
    const int aps = graph_.num_aps;
    run<ClearPinGradient>(0, graph_.num_pins, values);
    run<StartEndpoint>(0, graph_.num_endpoints, aps);
    auto edited = levels_.rbegin();
    for (int level = static_cast<int>(graph_.level_begin.size()) - 2;
         level >= 0;
         level--) {
      const int begin = graph_.level_begin[level];
      const int end = graph_.level_begin[level + 1];
      for (; edited != levels_.rend() && edited->level == level; ++edited) {
        run<Listed<LoadGradient>>(edited->loads, values);
        run<Listed<SumDriverGradient>>(edited->drivers, values);
        run<Listed<ArcGradient>>(edited->arcs, aps);
      }
      run<FirstNet<LoadGradient>>(
          graph_.load_begin[begin], graph_.load_begin[end], values);
      run<SumDriverGradient>(begin, end, values);
      run<ArcGradient>(graph_.arc_begin[begin], graph_.arc_begin[end], aps);
    }
    run<NetGradient>(0, graph_.num_drivers, values);
  }

  void edit(const GraphPatch& patch) override
  {
    const int scenes = graph_.num_scenes;
    append(load_ids_, patch.load_id_begin, patch.load_ids);
    append(wires_, patch.wire_begin, patch.wires);
    const size_t node = patch.node_begin;
    used_nodes_ = node + patch.nodes.parent.size();
    append(node_parent_, node, patch.nodes.parent);
    append(node_end_, node, patch.nodes.end);
    append(node_driver_, node, patch.node_drivers);
    append(node_x_, node, patch.nodes.x);
    append(node_y_, node, patch.nodes.y);
    append(node_res_, node * scenes, patch.nodes.res);
    append(node_cap_, node * scenes, patch.nodes.cap);
    scatter(nets_, patch.nets, patch.net_ranges, 1);
    scatter(links_, patch.loads, patch.links, 1);
    levels_ = patch.levels;
    if (patch.items.size() > item_capacity_) {
      item_capacity_ = 2 * patch.items.size();
      backend_.allocate(items_, item_capacity_);
      view_.items = items_;
    }
    append(items_, 0, patch.items);
  }

  void wait() override { backend_.wait(); }

  void setPinCaps(const std::vector<float>& caps) override
  {
    backend_.write(view_.pin_cap, caps);
  }
  void setTolerance(double tolerance) override { view_.tolerance = tolerance; }
  void setSmoothing(float seconds) override { view_.smoothing = seconds; }

  TimerResults results() override
  {
    TimerResults r;
    r.pin_slew = backend_.read(view_.pin_slew, pin_values_);
    r.pin_arrival
        = backend_.read(view_.pin_arrival, pin_values_ * graph_.num_classes);
    r.driver_slew = backend_.read(view_.driver_slew, driver_values_);
    r.driver_arrival = backend_.read(view_.driver_arrival,
                                     driver_values_ * graph_.num_classes);
    for (const GateSolution& s : backend_.read(view_.solutions, arc_values_)) {
      r.arc_delay.push_back(s.delay);
    }
    r.end_slack = endSlacks();
    return r;
  }

  TimerGradients gradients() override
  {
    TimerGradients r;
    r.pin_cap = backend_.read(view_.pin_cap_grad, load_values_);
    r.pin_slew = backend_.read(view_.pin_slew_grad, load_values_);
    const size_t classes = graph_.num_classes;
    r.pin_arrival
        = backend_.read(view_.pin_arrival_grad, load_values_ * classes);
    r.pin_required = backend_.read(view_.pin_required, load_values_ * classes);
    r.driver_arrival
        = backend_.read(view_.driver_arrival_grad, driver_values_ * classes);
    r.arc_delay = backend_.read(view_.arc_delay_grad, arc_values_);
    r.arc_slew = backend_.read(view_.arc_slew_grad, arc_values_);
    return r;
  }

  std::vector<float> endSlacks() override
  {
    return backend_.read(view_.end_slack, graph_.ends.size());
  }

 protected:
  using Interface::graph_;

  template <class Step>
  void run(int begin, int end, int inner)
  {
    if (begin < end) {
      backend_.template run<Step>(view_, begin, end, inner);
    }
  }

  template <class Step>
  void run(const EditedLevel::Range& range, int inner)
  {
    run<Step>(range.begin, range.end, inner);
  }

  template <class T>
  void append(T* to, size_t begin, const std::vector<T>& values)
  {
    if (!values.empty()) {
      backend_.write(to + begin, values);
    }
  }

  // Write rows of an array.
  template <class T>
  void scatter(T* to,
               const std::vector<int>& rows,
               const std::vector<T>& values,
               int width)
  {
    if (rows.empty()) {
      return;
    }
    const size_t row_bytes = rows.size() * sizeof(int);
    const size_t offset = (row_bytes + 15) / 16 * 16;
    const size_t bytes = offset + values.size() * sizeof(T);
    if (bytes > staging_size_) {
      staging_size_ = 2 * bytes;
      backend_.allocate(staging_, staging_size_);
    }
    int* staged_rows = reinterpret_cast<int*>(staging_);
    T* staged_values = reinterpret_cast<T*>(staging_ + offset);
    backend_.write(staged_rows, rows);
    backend_.write(staged_values, values);
    const ScatterView<T> view{to, staged_values, staged_rows, width};
    backend_.template run<Scatter<T>>(view, 0, rows.size(), width);
    backend_.wait();
  }

  template <class T>
  void copy(T*& to, const std::vector<T>& from, size_t capacity)
  {
    backend_.allocate(to, std::max(from.size(), capacity));
    append(to, 0, from);
  }

  void initNets(const TimingGraph& graph)
  {
    std::vector<NetRange> nets(graph.num_drivers);
    std::vector<int> node_driver(graph.nodes.parent.size());
    for (int i = 0; i < graph.numNetlistDrivers(); i++) {
      nets[i] = {graph.load_begin[i],
                 graph.load_begin[i + 1] - graph.load_begin[i],
                 graph.node_begin[i],
                 graph.node_begin[i + 1] - graph.node_begin[i]};
      std::fill(node_driver.begin() + graph.node_begin[i],
                node_driver.begin() + graph.node_begin[i + 1],
                i);
    }
    const int num_loads = graph.numNetlistLoads();
    std::vector<LoadLink> links(graph.num_loads);
    std::vector<int> load_ids(num_loads);
    for (int i = 0; i < num_loads; i++) {
      links[i]
          = {graph.load_driver[i], graph.load_node[i], graph.wire_begin[i]};
      load_ids[i] = i;
    }
    copy(nets_, nets, 0);
    copy(links_, links, 0);
    copy(load_ids_, load_ids, graph.load_id_capacity);
    copy(wires_, graph.wires, graph.wire_capacity);
    copy(node_parent_, graph.nodes.parent, graph.node_capacity);
    copy(node_end_, graph.nodes.end, graph.node_capacity);
    copy(node_driver_, node_driver, graph.node_capacity);
    copy(node_x_, graph.nodes.x, graph.node_capacity);
    copy(node_y_, graph.nodes.y, graph.node_capacity);
    const size_t values = graph.node_capacity * graph.num_scenes;
    copy(node_res_, graph.nodes.res, values);
    copy(node_cap_, graph.nodes.cap, values);
    TimerView& g = view_;
    g.nets = nets_;
    g.links = links_;
    g.load_ids = load_ids_;
    g.wires = wires_;
    g.node_parent = node_parent_;
    g.node_end = node_end_;
    g.node_driver = node_driver_;
    g.node_x = node_x_;
    g.node_y = node_y_;
    g.node_res = node_res_;
    g.node_cap = node_cap_;
    num_nodes_ = std::max(graph.nodes.parent.size(), graph.node_capacity);
    used_nodes_ = graph.nodes.parent.size();
    num_wires_ = std::max(graph.wires.size(), graph.wire_capacity);
  }

  void init(const TimingGraph& graph)
  {
    const size_t values = graph.valuesPerPin();
    const size_t classes = graph.num_classes;
    const size_t first_source = graph.num_loads * values;
    pin_values_ = graph.num_pins * values;
    load_values_ = graph.num_loads * values;
    driver_values_ = graph.num_drivers * values;
    arc_values_ = graph.arcs.size() * graph.num_aps;

    TimerView& g = view_;
    g.num_aps = graph.num_aps;
    g.num_scenes = graph.num_scenes;
    g.num_classes = graph.num_classes;
    g.num_loads = graph.num_loads;
    g.tolerance = 0.01;
    g.smoothing = 0.0f;
    g.thresholds = backend_.input(graph.thresholds);
    g.tables = backend_.input(graph.tables);
    g.table_data = backend_.input(graph.table_data);
    g.models = backend_.input(graph.models);
    g.first_driver = backend_.input(graph.load_driver);
    initNets(graph);
    g.arc_begin = backend_.input(graph.arc_begin);
    g.arc_driver = backend_.input(graph.arc_driver);
    g.arcs = backend_.input(graph.arcs);
    g.fanout_begin = backend_.input(graph.fanout_begin);
    g.fanout_arcs = backend_.input(graph.fanout_arcs);
    g.port_pin = backend_.input(graph.port_pin);
    g.driver_library = backend_.input(graph.driver_library);
    g.driver_cap = backend_.input(graph.driver_cap);
    g.pin_library = backend_.input(graph.pin_library);
    g.ends = backend_.input(graph.ends);
    g.end_begin = backend_.input(graph.end_begin);

    backend_.allocate(g.pin_cap, load_values_);
    backend_.allocate(g.pin_slew, pin_values_);
    backend_.allocate(g.pin_arrival, pin_values_ * classes);
    backend_.allocate(g.driver_slew, driver_values_);
    backend_.allocate(g.driver_arrival, driver_values_ * classes);
    backend_.allocate(g.arrival_sum, driver_values_ * classes);
    backend_.allocate(g.pi_models, driver_values_);
    backend_.allocate(g.moments, num_nodes_ * values);
    backend_.allocate(g.solutions, arc_values_);
    backend_.allocate(g.wire_solutions, num_wires_ * graph.num_aps);
    backend_.allocate(g.wire_delay, load_values_);
    backend_.allocate(g.wire_arc, load_values_);
    backend_.allocate(g.slew_arc, load_values_);
    backend_.allocate(g.end_slack, graph.ends.size());

    backend_.write(g.pin_cap, graph.pin_cap);
    backend_.write(g.pin_slew + first_source, graph.source_slew);
    backend_.write(g.pin_arrival + first_source * classes,
                   graph.source_arrival);
  }

  void allocateGradients()
  {
    TimerView& g = view_;
    if (g.endpoint_weight != nullptr) {
      return;
    }
    const size_t classes = graph_.num_classes;
    backend_.allocate(
        g.endpoint_weight,
        static_cast<size_t>(graph_.num_endpoints) * graph_.num_aps);
    backend_.allocate(g.driver_slew_grad, driver_values_);
    backend_.allocate(g.pin_required, pin_values_ * classes);
    backend_.allocate(g.driver_required, driver_values_ * classes);
    backend_.allocate(g.pin_slew_grad, pin_values_);
    backend_.allocate(g.pin_arrival_grad, pin_values_ * classes);
    backend_.allocate(g.pin_cap_grad, load_values_);
    backend_.allocate(g.elmore_grad, load_values_);
    backend_.allocate(g.wire_grad, load_values_);
    backend_.allocate(g.slew_grad, load_values_);
    backend_.allocate(g.driver_arrival_grad, driver_values_ * classes);
    backend_.allocate(g.node_grad, num_nodes_ * graph_.valuesPerPin() * 3);
    backend_.allocate(g.arc_delay_grad, arc_values_);
    backend_.allocate(g.arc_slew_grad, arc_values_);
    backend_.allocate(g.arc_input_grad, arc_values_);
    backend_.allocate(g.arc_arrival_grad, arc_values_ * classes);
    backend_.allocate(g.arc_pi_grad, arc_values_);
  }

  Backend backend_;
  TimerView view_{};
  size_t pin_values_;
  size_t load_values_;
  size_t driver_values_;
  size_t arc_values_;

  // Editable nets.
  NetRange* nets_;
  LoadLink* links_;
  int* load_ids_;
  TimingWire* wires_;
  int* node_parent_;
  int* node_end_;
  int* node_driver_;
  int* node_x_;
  int* node_y_;
  float* node_res_;
  float* node_cap_;
  size_t num_nodes_;
  int used_nodes_;
  size_t num_wires_;
  std::vector<EditedLevel> levels_;
  int* items_ = nullptr;
  size_t item_capacity_ = 0;
  char* staging_ = nullptr;
  size_t staging_size_ = 0;
};

}  // namespace opt
