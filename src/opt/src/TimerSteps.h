// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#pragma once

#include "TimerKernels.h"
#include "TimingGraph.h"

// Steps of a timing update. Each handles one item, e.g. a driver, for one
// analysis point and transition (k = 2 * ap + rf) or one analysis point. Items
// of a level are independent, so the CPU and GPU timers only differ in their
// loops.
namespace opt {

struct PiModel
{
  float c2;
  float rpi;
  float c1;
  bool has_wire;
};

struct NodeMoments
{
  double y1, y2, y3;
  double elmore;
};

struct WireSolution
{
  float delay;
  float slew;
};

// Gradient to the inputs of the gate that sets the wire delay or slew of a
// load.
struct LoadPartials
{
  float d[kGateInputs];
};

struct PiGradient
{
  float c2;
  float rpi;
  float c1;
};

struct TimerView
{
  int num_aps;
  int num_scenes;
  int num_classes;
  double tolerance;  // of the delay calculation, relative
  float smoothing;   // of the arrival max in the gradients, seconds

  const WaveThresholds* thresholds;
  const TimingTable* tables;
  const float* table_data;
  const ArcModel* models;
  const NetRange* nets;   // [driver]
  const LoadLink* links;  // [load]
  const int* load_ids;
  const int* first_driver;  // [load], in the netlist
  const int* arc_begin;
  const int* arc_driver;
  const TimingArcData* arcs;
  const TimingWire* wires;
  const int* fanout_begin;
  const int* fanout_arcs;
  const int* port_pin;
  const int* driver_library;
  const float* driver_cap;
  const int* node_parent;
  const int* node_end;  // of the subtree
  const int* node_driver;
  const int* node_x;
  const int* node_y;
  const float* node_res;
  const float* node_cap;
  const int* pin_library;
  const TimingEnd* ends;
  const int* end_begin;
  const int* items;  // of the edited nets

  // Limits for the violation gradients. Only set by the sizer.
  int num_loads;
  const float* load_max_slew;   // [load][scene]
  const float* driver_max_cap;  // [driver][scene]
  const float* slew_weight;     // [scene]
  const float* cap_weight;

  // Forward.
  float* pin_cap;                // [load][k]
  float* pin_slew;               // [pin][k]
  float* pin_arrival;            // [pin][k][class]
  float* driver_slew;            // [driver][k]
  float* driver_arrival;         // [driver][k][class]
  float* arrival_sum;            // [driver][k][class]
  PiModel* pi_models;            // [driver][k]
  NodeMoments* moments;          // [node][k]
  GateSolution* solutions;       // [arc][ap]
  WireSolution* wire_solutions;  // [wire][ap]
  float* wire_delay;             // [load][k]
  uint16_t* wire_arc;            // [load][k], arc that sets the wire delay
  uint16_t* slew_arc;            // [load][k], arc that sets the slew
  float* end_slack;              // [end]

  // Backward.
  float* endpoint_weight;      // [endpoint][ap], per second of slack
  float* pin_slew_grad;        // [pin][k]
  float* pin_arrival_grad;     // [pin][k][class]
  float* pin_cap_grad;         // [load][k]
  float* elmore_grad;          // [load][k]
  LoadPartials* wire_grad;     // [load][k]
  LoadPartials* slew_grad;     // [load][k]
  float* driver_arrival_grad;  // [driver][k][class]
  double* node_grad;           // [node][k][3]
  float* driver_slew_grad;     // [driver][k]
  float* pin_required;         // [pin][k][class]
  float* driver_required;      // [driver][k][class]
  float* arc_delay_grad;       // [arc][ap]
  float* arc_slew_grad;        // [arc][ap]
  float* arc_input_grad;       // [arc][ap], to the input slew
  float* arc_arrival_grad;     // [arc][ap][class]
  PiGradient* arc_pi_grad;     // [arc][ap]

  OPT_HD int values() const { return 2 * num_aps; }
  OPT_HD int load(const NetRange& net, int i) const
  {
    return load_ids[net.load_begin + i];
  }
  OPT_HD GateTables gateTables(const TimingArcData& arc, int ap) const
  {
    return {tables, table_data, models[arc.model + ap]};
  }
  OPT_HD GateInputs gateInputs(const TimingArcData& arc,
                               int ap,
                               const PiModel& pi) const
  {
    return {pin_slew[static_cast<size_t>(arc.from_pin) * values() + 2 * ap
                     + arc.from_rf],
            pi.c2,
            pi.rpi,
            pi.c1};
  }
};

constexpr uint16_t kNoArc = 0xffff;

////////////////////////////////////////////////////////////////
// Forward

// O'Brien/Savarino pi model and elmore delays of a net.
struct ReduceNet
{
  OPT_HD static void run(const TimerView& g, int driver, int k)
  {
    const int values = g.values();
    const int scene = k >> 2;
    const NetRange& net = g.nets[driver];
    PiModel& pi = g.pi_models[static_cast<size_t>(driver) * values + k];
    float cap = g.driver_cap[static_cast<size_t>(driver) * values + k];
    for (int i = 0; i < net.load_count; i++) {
      const int load = g.load(net, i);
      cap += g.pin_cap[static_cast<size_t>(load) * values + k];
    }
    pi = {0.0f, 0.0f, cap, false};
    const size_t begin = net.node_begin;
    const int count = net.node_count;
    if (count == 0) {
      return;
    }

    auto node = [&](int i) -> NodeMoments& {
      return g.moments[(begin + i) * values + k];
    };
    auto res = [&](int i) -> double {
      return g.node_res[(begin + i) * g.num_scenes + scene];
    };
    for (int i = 0; i < count; i++) {
      node(i) = {g.node_cap[(begin + i) * g.num_scenes + scene], 0.0, 0.0, 0.0};
    }
    node(0).y1 += g.driver_cap[static_cast<size_t>(driver) * values + k];
    for (int i = 0; i < net.load_count; i++) {
      const int load = g.load(net, i);
      node(g.links[load].node).y1
          += g.pin_cap[static_cast<size_t>(load) * values + k];
    }
    for (int i = count - 1; i > 0; i--) {
      const NodeMoments& n = node(i);
      NodeMoments& parent = node(g.node_parent[begin + i]);
      const double r = res(i);
      parent.y1 += n.y1;
      parent.y2 += n.y2 - r * n.y1 * n.y1;
      parent.y3 += n.y3 - 2 * r * n.y1 * n.y2 + r * r * n.y1 * n.y1 * n.y1;
    }
    for (int i = 1; i < count; i++) {
      node(i).elmore
          = node(g.node_parent[begin + i]).elmore + res(i) * node(i).y1;
    }
    const NodeMoments& root = node(0);
    float c1 = root.y1;
    float c2 = 0.0f;
    float rpi = 0.0f;
    if (root.y2 != 0.0 || root.y3 != 0.0) {
      c1 = root.y2 * root.y2 / root.y3;
      c2 = root.y1 - root.y2 * root.y2 / root.y3;
      rpi = -root.y3 * root.y3 / (root.y2 * root.y2 * root.y2);
    }
    if (c1 + c2 >= cap * (1.0f - 1e-6f)) {
      pi = {c2, rpi, c1, true};
    }
  }
};

OPT_HD inline float loadElmore(const TimerView& g, int load, int k)
{
  const LoadLink& link = g.links[load];
  if (!g.pi_models[static_cast<size_t>(link.driver) * g.values() + k]
           .has_wire) {
    return 0.0f;
  }
  const size_t node
      = static_cast<size_t>(g.nets[link.driver].node_begin) + link.node;
  return g.moments[node * g.values() + k].elmore;
}

struct SolveArc
{
  OPT_HD static void run(const TimerView& g, int a, int ap)
  {
    const TimingArcData& arc = g.arcs[a];
    if (!(arc.slew_aps >> ap & 1)) {
      return;
    }
    const int driver = g.arc_driver[a];
    const PiModel& pi = g.pi_models[static_cast<size_t>(driver) * g.values()
                                    + 2 * ap + arc.to_rf];
    const GateInputs in = g.gateInputs(arc, ap, pi);
    DmpSolver solver(g.gateTables(arc, ap),
                     g.thresholds[2 * g.driver_library[driver] + arc.to_rf],
                     in.in_slew,
                     in.c2,
                     in.rpi,
                     in.c1,
                     g.tolerance);
    g.solutions[static_cast<size_t>(a) * g.num_aps + ap] = solver.solve();
  }
};

// Softmax weight of an arrival that is delta worse than the worst one.
OPT_HD inline float arrivalWeight(float delta, float smoothing)
{
  if (delta == 0.0f) {
    return 1.0f;
  }
  return smoothing > 0.0f ? expf(-fabsf(delta) / smoothing) : 0.0f;
}

struct MergeDriver
{
  OPT_HD static void run(const TimerView& g, int driver, int k)
  {
    const int values = g.values();
    const int classes = g.num_classes;
    const int ap = k >> 1;
    const int rf = k & 1;
    const bool is_max = TimingGraph::isMax(ap);
    const size_t index = static_cast<size_t>(driver) * values + k;
    float* arrivals = g.driver_arrival + index * classes;
    float* sums = g.arrival_sum + index * classes;
    if (g.port_pin[driver] >= 0) {
      const size_t source
          = static_cast<size_t>(g.port_pin[driver]) * values + k;
      g.driver_slew[index] = g.pin_slew[source];
      for (int c = 0; c < classes; c++) {
        arrivals[c] = g.pin_arrival[source * classes + c];
        sums[c] = 1.0f;
      }
      return;
    }

    float slew = initValue(is_max);
    for (int a = g.arc_begin[driver]; a < g.arc_begin[driver + 1]; a++) {
      const TimingArcData& arc = g.arcs[a];
      if (arc.to_rf == rf && (arc.slew_aps >> ap & 1)) {
        slew = merge(is_max,
                     g.solutions[static_cast<size_t>(a) * g.num_aps + ap].slew,
                     slew);
      }
    }
    g.driver_slew[index] = fabsf(slew) < kNoValue ? slew : 0.0f;

    for (int c = 0; c < classes; c++) {
      arrivals[c] = initValue(is_max);
      for (int a = g.arc_begin[driver]; a < g.arc_begin[driver + 1]; a++) {
        arrivals[c] = merge(is_max, arcArrival(g, a, ap, rf, c), arrivals[c]);
      }
      sums[c] = 0.0f;
      if (fabsf(arrivals[c]) < kNoValue) {
        for (int a = g.arc_begin[driver]; a < g.arc_begin[driver + 1]; a++) {
          const float arrival = arcArrival(g, a, ap, rf, c);
          if (fabsf(arrival) < kNoValue) {
            sums[c] += arrivalWeight(arrivals[c] - arrival, g.smoothing);
          }
        }
      }
    }
  }

  OPT_HD static float arcArrival(const TimerView& g,
                                 int a,
                                 int ap,
                                 int rf,
                                 int path_class)
  {
    const TimingArcData& arc = g.arcs[a];
    const float none = initValue(TimingGraph::isMax(ap));
    if (arc.to_rf != rf || !(arc.arrival_aps & arc.slew_aps & (1 << ap))) {
      return none;
    }
    const size_t from
        = static_cast<size_t>(arc.from_pin) * g.values() + 2 * ap + arc.from_rf;
    const float arrival = g.pin_arrival[from * g.num_classes + path_class];
    return fabsf(arrival) < kNoValue
               ? arrival
                     + g.solutions[static_cast<size_t>(a) * g.num_aps + ap]
                           .delay
               : none;
  }
};

// Wire delay and slew of a load for one arc of the driver.
struct SolveWire
{
  OPT_HD static void run(const TimerView& g, int wire, int ap)
  {
    const TimingWire& w = g.wires[wire];
    const TimingArcData& arc = g.arcs[w.arc];
    const int driver = g.arc_driver[w.arc];
    if (!(arc.slew_aps >> ap & 1) || g.links[w.load].driver != driver) {
      return;
    }
    const int values = g.values();
    const int k = 2 * ap + arc.to_rf;
    const PiModel& pi = g.pi_models[static_cast<size_t>(driver) * values + k];
    const int library = g.driver_library[driver];
    const int load_library = g.pin_library[w.load];
    const WaveThresholds& th = g.thresholds[2 * library + arc.to_rf];
    const GateSolution& s
        = g.solutions[static_cast<size_t>(w.arc) * g.num_aps + ap];
    const float elmore = loadElmore(g, w.load, k);
    double delay = elmore;
    double slew = s.slew;
    if (pi.has_wire && !usesElmore(s, elmore)) {
      const GateInputs in = g.gateInputs(arc, ap, pi);
      DmpSolver solver(g.gateTables(arc, ap),
                       th,
                       in.in_slew,
                       in.c2,
                       in.rpi,
                       in.c1,
                       g.tolerance);
      solver.setDriver(s.t0, s.dt, s.ceff);
      findLoadDelay(solver, s, th, elmore, delay, slew);
    }
    if (load_library != library) {
      adjustThresholds(th,
                       g.thresholds[2 * load_library + arc.to_rf],
                       arc.to_rf,
                       delay,
                       slew);
    }
    g.wire_solutions[static_cast<size_t>(wire) * g.num_aps + ap]
        = {static_cast<float>(delay), static_cast<float>(slew)};
  }
};

struct PropagateLoad
{
  OPT_HD static void run(const TimerView& g, int load, int k)
  {
    const int values = g.values();
    const int classes = g.num_classes;
    const int ap = k >> 1;
    const int rf = k & 1;
    const bool is_max = TimingGraph::isMax(ap);
    const int driver = g.links[load].driver;
    const size_t index = static_cast<size_t>(load) * values + k;
    const size_t driver_index = static_cast<size_t>(driver) * values + k;
    const int library = g.driver_library[driver];
    const int load_library = g.pin_library[load];
    const WaveThresholds& th = g.thresholds[2 * library + rf];
    const WaveThresholds& load_th = g.thresholds[2 * load_library + rf];
    const float elmore = loadElmore(g, load, k);

    float wire_delay = initValue(is_max);
    float pin_slew = initValue(is_max);
    g.wire_arc[index] = kNoArc;
    g.slew_arc[index] = kNoArc;
    if (g.port_pin[driver] >= 0) {
      double delay = -elmore * log(1.0 - load_th.input_vth);
      double slew = g.driver_slew[driver_index]
                    + elmore * log((1.0 - load_th.vl) / (1.0 - load_th.vh))
                          / load_th.slew_derate;
      if (load_library != library) {
        adjustThresholds(th, load_th, rf, delay, slew);
      }
      wire_delay = delay;
      pin_slew = slew;
    } else {
      const int wire_begin = g.links[load].wire_begin;
      const int wire_end
          = wire_begin + g.arc_begin[driver + 1] - g.arc_begin[driver];
      for (int w = wire_begin; w < wire_end; w++) {
        const TimingArcData& arc = g.arcs[g.wires[w].arc];
        if (arc.to_rf != rf || !(arc.slew_aps >> ap & 1)) {
          continue;
        }
        const auto& [delay, slew]
            = g.wire_solutions[static_cast<size_t>(w) * g.num_aps + ap];
        if (is_max ? delay > wire_delay : delay < wire_delay) {
          wire_delay = delay;
          g.wire_arc[index] = w - wire_begin;
        }
        if (is_max ? slew > pin_slew : slew < pin_slew) {
          pin_slew = slew;
          g.slew_arc[index] = w - wire_begin;
        }
      }
      if (g.wire_arc[index] == kNoArc) {
        wire_delay = 0.0f;
      }
      if (g.slew_arc[index] == kNoArc) {
        pin_slew = 0.0f;
      }
    }
    g.wire_delay[index] = wire_delay;
    g.pin_slew[index] = pin_slew;
    for (int c = 0; c < classes; c++) {
      const float arrival = g.driver_arrival[driver_index * classes + c];
      g.pin_arrival[index * classes + c]
          = fabsf(arrival) < kNoValue ? arrival + wire_delay : arrival;
    }
  }
};

struct FindEndSlack
{
  OPT_HD static void run(const TimerView& g, int i, int)
  {
    const TimingEnd& end = g.ends[i];
    const size_t index
        = static_cast<size_t>(end.pin) * g.values() + 2 * end.ap + end.rf;
    const float arrival = g.pin_arrival[index * g.num_classes + end.path_class];
    if (fabsf(arrival) >= kNoValue) {
      g.end_slack[i] = kNoValue;
      return;
    }
    const float margin = end.check < 0 ? 0.0f
                                       : lookup(g.tables[end.check],
                                                g.table_data,
                                                end.clk_slew,
                                                g.pin_slew[index]);
    g.end_slack[i] = TimingGraph::isMax(end.ap)
                         ? end.required - margin - arrival
                         : arrival - (end.required + margin);
  }
};

////////////////////////////////////////////////////////////////
// Backward

struct ClearPinGradient
{
  OPT_HD static void run(const TimerView& g, int pin, int k)
  {
    const size_t index = static_cast<size_t>(pin) * g.values() + k;
    g.pin_slew_grad[index] = 0.0f;
    if (g.load_max_slew != nullptr && pin < g.num_loads
        && TimingGraph::isMax(k >> 1)) {
      const int scene = k >> 2;
      const float limit
          = g.load_max_slew[static_cast<size_t>(pin) * g.num_scenes + scene];
      if (g.pin_slew[index] > limit) {
        g.pin_slew_grad[index] = -g.slew_weight[scene];
      }
    }
    const float unconstrained = initValue(!TimingGraph::isMax(k >> 1));
    for (int c = 0; c < g.num_classes; c++) {
      g.pin_arrival_grad[index * g.num_classes + c] = 0.0f;
      g.pin_required[index * g.num_classes + c] = unconstrained;
    }
  }
};

// Endpoint required times. The gradient starts from the worst path end, since
// TNS and WNS only depend on it.
struct StartEndpoint
{
  OPT_HD static void run(const TimerView& g, int endpoint, int ap)
  {
    const bool is_max = TimingGraph::isMax(ap);
    int worst = -1;
    float slack = kNoValue;
    for (int i = g.end_begin[endpoint]; i < g.end_begin[endpoint + 1]; i++) {
      const TimingEnd& end = g.ends[i];
      if (end.ap != ap || g.end_slack[i] >= kNoValue) {
        continue;
      }
      if (g.end_slack[i] < slack) {
        slack = g.end_slack[i];
        worst = i;
      }
      const size_t index
          = (static_cast<size_t>(end.pin) * g.values() + 2 * ap + end.rf)
                * g.num_classes
            + end.path_class;
      const float arrival = g.pin_arrival[index];
      g.pin_required[index]
          = merge(!is_max,
                  is_max ? arrival + g.end_slack[i] : arrival - g.end_slack[i],
                  g.pin_required[index]);
    }
    const float weight = g.endpoint_weight[endpoint * g.num_aps + ap];
    if (worst < 0 || weight == 0.0f) {
      return;
    }
    const TimingEnd& end = g.ends[worst];
    const size_t index
        = static_cast<size_t>(end.pin) * g.values() + 2 * ap + end.rf;
    g.pin_arrival_grad[index * g.num_classes + end.path_class]
        = is_max ? -weight : weight;
    if (end.check >= 0) {
      g.pin_slew_grad[index] = -weight
                               * lookupSlope(g.tables[end.check],
                                             g.table_data,
                                             end.clk_slew,
                                             g.pin_slew[index])
                                     .d2;
    }
  }
};

// Collect the gradients of the arcs a load drives and pass them to the arcs
// that set its wire delay and slew.
struct LoadGradient
{
  OPT_HD static void run(const TimerView& g, int load, int k)
  {
    const int values = g.values();
    const int classes = g.num_classes;
    const int ap = k >> 1;
    const int rf = k & 1;
    const size_t index = static_cast<size_t>(load) * values + k;
    float slew_grad = g.pin_slew_grad[index];
    float* arrival_grad = g.pin_arrival_grad + index * classes;
    float* required = g.pin_required + index * classes;
    const bool is_max = TimingGraph::isMax(ap);
    for (int i = g.fanout_begin[load]; i < g.fanout_begin[load + 1]; i++) {
      const int a = g.fanout_arcs[i];
      if (g.arcs[a].from_rf != rf) {
        continue;
      }
      const size_t arc_index = static_cast<size_t>(a) * g.num_aps + ap;
      slew_grad += g.arc_input_grad[arc_index];
      const TimingArcData& arc = g.arcs[a];
      const bool has_arrival = arc.arrival_aps & arc.slew_aps & (1 << ap);
      const size_t to
          = static_cast<size_t>(g.arc_driver[a]) * values + 2 * ap + arc.to_rf;
      for (int c = 0; c < classes; c++) {
        arrival_grad[c] += g.arc_arrival_grad[arc_index * classes + c];
        const float to_required = g.driver_required[to * classes + c];
        if (has_arrival && fabsf(to_required) < kNoValue) {
          required[c] = merge(
              !is_max, to_required - g.solutions[arc_index].delay, required[c]);
        }
      }
    }
    g.pin_slew_grad[index] = slew_grad;
    float wire_grad = 0.0f;
    for (int c = 0; c < classes; c++) {
      wire_grad += arrival_grad[c];
    }

    g.elmore_grad[index] = 0.0f;
    g.wire_grad[index] = {};
    g.slew_grad[index] = {};
    if (wire_grad == 0.0f && slew_grad == 0.0f) {
      return;
    }
    const int driver = g.links[load].driver;
    const PiModel& pi = g.pi_models[static_cast<size_t>(driver) * values + k];
    const int library = g.driver_library[driver];
    const WaveThresholds& th = g.thresholds[2 * library + rf];
    const WaveThresholds& load_th = g.thresholds[2 * g.pin_library[load] + rf];
    const float elmore = loadElmore(g, load, k);

    if (g.port_pin[driver] >= 0) {
      if (pi.has_wire) {
        LoadDual delay, slew;
        delay.d[kElmore] = -log(1.0 - load_th.input_vth);
        slew.d[kElmore] = log((1.0 - load_th.vl) / (1.0 - load_th.vh))
                          / load_th.slew_derate;
        adjustThresholds(th, load_th, rf, delay, slew);
        g.elmore_grad[index]
            = wire_grad * delay.d[kElmore] + slew_grad * slew.d[kElmore];
      }
      return;
    }

    const int wire_arc = g.wire_arc[index];
    const int slew_arc = g.slew_arc[index];
    LoadDual delay, slew;
    double elmore_grad = 0.0;
    if (wire_grad != 0.0f && wire_arc != kNoArc) {
      findSlopes(g, driver, wire_arc, ap, pi, th, load_th, elmore, delay, slew);
      for (int i = 0; i < kGateInputs; i++) {
        g.wire_grad[index].d[i] = wire_grad * delay.d[i];
      }
      elmore_grad += wire_grad * delay.d[kElmore];
    }
    if (slew_grad != 0.0f && slew_arc != kNoArc) {
      if (wire_grad == 0.0f || slew_arc != wire_arc) {
        findSlopes(
            g, driver, slew_arc, ap, pi, th, load_th, elmore, delay, slew);
      }
      for (int i = 0; i < kGateInputs; i++) {
        g.slew_grad[index].d[i] = slew_grad * slew.d[i];
      }
      elmore_grad += slew_grad * slew.d[kElmore];
    }
    g.elmore_grad[index] = pi.has_wire ? elmore_grad : 0.0;
  }

 private:
  OPT_HD static void findSlopes(const TimerView& g,
                                int driver,
                                int driver_arc,
                                int ap,
                                const PiModel& pi,
                                const WaveThresholds& th,
                                const WaveThresholds& load_th,
                                float elmore,
                                LoadDual& delay,
                                LoadDual& slew)
  {
    const int a = g.arc_begin[driver] + driver_arc;
    const TimingArcData& arc = g.arcs[a];
    loadDelaySlopes(g.gateTables(arc, ap),
                    th,
                    g.gateInputs(arc, ap, pi),
                    g.solutions[static_cast<size_t>(a) * g.num_aps + ap],
                    elmore,
                    g.tolerance,
                    delay,
                    slew);
    adjustThresholds(th, load_th, arc.to_rf, delay, slew);
  }
};

struct SumDriverGradient
{
  OPT_HD static void run(const TimerView& g, int driver, int k)
  {
    const int classes = g.num_classes;
    const bool is_max = TimingGraph::isMax(k >> 1);
    const size_t index = static_cast<size_t>(driver) * g.values() + k;
    const NetRange& net = g.nets[driver];
    for (int c = 0; c < classes; c++) {
      float sum = 0.0f;
      float required = initValue(!is_max);
      for (int i = 0; i < net.load_count; i++) {
        const size_t load_index
            = static_cast<size_t>(g.load(net, i)) * g.values() + k;
        sum += g.pin_arrival_grad[load_index * classes + c];
        const float load_required = g.pin_required[load_index * classes + c];
        if (fabsf(load_required) < kNoValue) {
          required = merge(
              !is_max, load_required - g.wire_delay[load_index], required);
        }
      }
      g.driver_arrival_grad[index * classes + c] = sum;
      g.driver_required[index * classes + c] = required;
    }
    float slew_grad = 0.0f;
    for (int i = 0; i < net.load_count; i++) {
      slew_grad
          += g.pin_slew_grad[static_cast<size_t>(g.load(net, i)) * g.values()
                             + k];
    }
    g.driver_slew_grad[index] = slew_grad;
  }
};

struct ArcGradient
{
  OPT_HD static void run(const TimerView& g, int a, int ap)
  {
    const int values = g.values();
    const int classes = g.num_classes;
    const TimingArcData& arc = g.arcs[a];
    const size_t arc_index = static_cast<size_t>(a) * g.num_aps + ap;
    const int k = 2 * ap + arc.to_rf;
    const int driver = g.arc_driver[a];
    const size_t driver_index = static_cast<size_t>(driver) * values + k;

    float delay_grad = 0.0f;
    for (int c = 0; c < classes; c++) {
      float grad = g.driver_arrival_grad[driver_index * classes + c];
      if (grad != 0.0f) {
        const float arrival = MergeDriver::arcArrival(g, a, ap, arc.to_rf, c);
        const float worst = g.driver_arrival[driver_index * classes + c];
        grad = fabsf(arrival) < kNoValue
                   ? grad * arrivalWeight(worst - arrival, g.smoothing)
                         / g.arrival_sum[driver_index * classes + c]
                   : 0.0f;
      }
      g.arc_arrival_grad[arc_index * classes + c] = grad;
      delay_grad += grad;
    }
    g.arc_delay_grad[arc_index] = delay_grad;

    double d[kGateInputs] = {};
    float slew_grad = 0.0f;
    if (arc.slew_aps >> ap & 1) {
      const int driver_arc = a - g.arc_begin[driver];
      const NetRange& net = g.nets[driver];
      for (int i = 0; i < net.load_count; i++) {
        const size_t index = static_cast<size_t>(g.load(net, i)) * values + k;
        if (g.wire_arc[index] == driver_arc) {
          for (int j = 0; j < kGateInputs; j++) {
            d[j] += g.wire_grad[index].d[j];
          }
        }
        if (g.slew_arc[index] == driver_arc) {
          slew_grad += g.pin_slew_grad[index];
          for (int j = 0; j < kGateInputs; j++) {
            d[j] += g.slew_grad[index].d[j];
          }
        }
      }
      if (delay_grad != 0.0f) {
        const PiModel& pi = g.pi_models[driver_index];
        const Dual<kGateInputs> delay = gateDelaySlopes(
            g.gateTables(arc, ap),
            g.thresholds[2 * g.driver_library[driver] + arc.to_rf],
            g.gateInputs(arc, ap, pi),
            g.solutions[arc_index]);
        for (int i = 0; i < kGateInputs; i++) {
          d[i] += delay_grad * delay.d[i];
        }
      }
    }
    g.arc_slew_grad[arc_index] = slew_grad;
    g.arc_input_grad[arc_index] = d[kInSlew];
    g.arc_pi_grad[arc_index] = {static_cast<float>(d[kC2]),
                                static_cast<float>(d[kRpi]),
                                static_cast<float>(d[kC1])};
  }
};

// Reverse of ReduceNet.
struct NetGradient
{
  OPT_HD static void run(const TimerView& g, int driver, int k)
  {
    const int values = g.values();
    const int ap = k >> 1;
    const int scene = k >> 2;
    const NetRange& net = g.nets[driver];
    const PiModel& pi = g.pi_models[static_cast<size_t>(driver) * values + k];
    double c2 = 0.0;
    double rpi = 0.0;
    double c1 = 0.0;
    for (int a = g.arc_begin[driver]; a < g.arc_begin[driver + 1]; a++) {
      if (g.arcs[a].to_rf == (k & 1)) {
        const PiGradient& grad
            = g.arc_pi_grad[static_cast<size_t>(a) * g.num_aps + ap];
        c2 += grad.c2;
        rpi += grad.rpi;
        c1 += grad.c1;
      }
    }
    if (g.driver_max_cap != nullptr && (k & 3) == 2
        && pi.c1 + pi.c2
               > g.driver_max_cap[static_cast<size_t>(driver) * g.num_scenes
                                  + scene]) {
      c1 -= g.cap_weight[scene];
      c2 -= g.cap_weight[scene];
    }
    if (!pi.has_wire) {
      for (int i = 0; i < net.load_count; i++) {
        g.pin_cap_grad[static_cast<size_t>(g.load(net, i)) * values + k] = c1;
      }
      return;
    }

    const size_t begin = net.node_begin;
    const int count = net.node_count;
    auto node = [&](int i) -> const NodeMoments& {
      return g.moments[(begin + i) * values + k];
    };
    // Gradients to y1, y2 and y3. The first includes elmore.
    auto grad = [&](int i) -> double* {
      return g.node_grad + ((begin + i) * values + k) * 3;
    };
    for (int i = 0; i < count; i++) {
      grad(i)[0] = 0.0;
    }
    for (int i = 0; i < net.load_count; i++) {
      const int load = g.load(net, i);
      grad(g.links[load].node)[0]
          += g.elmore_grad[static_cast<size_t>(load) * values + k];
    }
    for (int i = count - 1; i > 0; i--) {
      grad(g.node_parent[begin + i])[0] += grad(i)[0];
    }

    const double y2 = node(0).y2;
    const double y3 = node(0).y3;
    double* root = grad(0);
    if (y2 != 0.0 || y3 != 0.0) {
      const double c1_y2 = 2.0 * y2 / y3;
      const double c1_y3 = -y2 * y2 / (y3 * y3);
      root[0] = c2;
      root[1] = (c1 - c2) * c1_y2 + rpi * 3.0 * y3 * y3 / (y2 * y2 * y2 * y2);
      root[2] = (c1 - c2) * c1_y3 - rpi * 2.0 * y3 / (y2 * y2 * y2);
    } else {
      root[0] = c1;
      root[1] = 0.0;
      root[2] = 0.0;
    }
    for (int i = 1; i < count; i++) {
      const double* parent = grad(g.node_parent[begin + i]);
      const double r = g.node_res[(begin + i) * g.num_scenes + scene];
      const double n1 = node(i).y1;
      const double n2 = node(i).y2;
      double* n = grad(i);
      n[0] = parent[0] - 2.0 * r * n1 * parent[1]
             + (3.0 * r * r * n1 * n1 - 2.0 * r * n2) * parent[2] + r * n[0];
      n[1] = parent[1] - 2.0 * r * n1 * parent[2];
      n[2] = parent[2];
    }
    for (int i = 0; i < net.load_count; i++) {
      const int load = g.load(net, i);
      g.pin_cap_grad[static_cast<size_t>(load) * values + k]
          = grad(g.links[load].node)[0];
    }
  }
};

////////////////////////////////////////////////////////////////

// Run a load step on loads still on their first net.
template <class Step>
struct FirstNet
{
  OPT_HD static void run(const TimerView& g, int load, int k)
  {
    if (g.links[load].driver == g.first_driver[load]) {
      Step::run(g, load, k);
    }
  }
};

// Run a step on the items of edited nets.
template <class Step>
struct Listed
{
  OPT_HD static void run(const TimerView& g, int i, int k)
  {
    Step::run(g, g.items[i], k);
  }
};

// Write values to rows of an array.
template <class T>
struct ScatterView
{
  T* to;
  const T* values;
  const int* rows;
  int width;
};

template <class T>
struct Scatter
{
  OPT_HD static void run(const ScatterView<T>& s, int i, int j)
  {
    s.to[static_cast<size_t>(s.rows[i]) * s.width + j]
        = s.values[static_cast<size_t>(i) * s.width + j];
  }
};

}  // namespace opt
