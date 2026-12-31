// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#pragma once

#include <cstdint>
#include <vector>

namespace sta {
class dbSta;
class TimingArc;
class Vertex;
}  // namespace sta
namespace est {
class EstimateParasitics;
}
namespace utl {
class Logger;
}

namespace opt {

// Offset of a table in table_data: axis 1, axis 2, then the values with axis 2
// varying fastest. Axes are input slew and load cap for gates, and clock and
// data slew for checks.
struct TimingTable
{
  int size1 = 0;
  int size2 = 0;
  int offset = 0;
};

// Table indices, -1 for none.
struct ArcModel
{
  int delay = -1;
  int slew = -1;
};

struct TimingArcData
{
  int from_pin;
  int model;  // models[model + ap]
  uint8_t from_rf;
  uint8_t to_rf;
  // Analysis points where the arc sets slews and propagates arrivals.
  uint16_t slew_aps;
  uint16_t arrival_aps;
};

// A load and an arc of its driver.
struct TimingWire
{
  int load;
  int arc;
};

// Loads and RC nodes of a net. Loads are a range of load_ids.
struct NetRange
{
  int load_begin = 0;
  int load_count = 0;
  int node_begin = 0;
  int node_count = 0;
};

// Net connection of a load, with one wire per arc of its driver.
struct LoadLink
{
  int driver = -1;
  int node = 0;  // relative to the net
  int wire_begin = 0;
};

// Worst path end per endpoint, transition, analysis point and path class.
struct TimingEnd
{
  int pin;
  int endpoint;
  int check;  // table index, -1 when the margin is part of required
  float clk_slew;
  float required;  // without the check margin
  uint8_t rf;
  uint8_t ap;
  uint8_t path_class;
};

// Measurement thresholds of a library, relative to the supply.
struct WaveThresholds
{
  double vth = 0.5;
  double input_vth = 0.5;
  double vl = 0.1;
  double vh = 0.9;
  double slew_derate = 1.0;

  bool operator==(const WaveThresholds&) const = default;
};

// RC trees of all nets. Nodes are in depth first order from the driver, so a
// subtree is a range.
struct RcTrees
{
  std::vector<int> parent;  // relative to the first node of the net
  std::vector<int> end;     // of the subtree, relative
  std::vector<int> x;
  std::vector<int> y;
  std::vector<float> res;  // [node][scene], to the parent
  std::vector<float> cap;  // [node][scene]
};

// Flat timing graph for the CPU and GPU timers. The clock network is not
// included. Clock pins are source pins with slews and arrivals from STA.
//
// An analysis point (ap) is 2 * scene + min_max, like in STA. Values per ap and
// transition are indexed with 2 * ap + rf.
//
// Pins are the loads of all drivers in driver order, then the source pins.
// Drivers are sorted by level.
//
// Paths from different clock edges, or that ignore clock latency, have
// different required times at an endpoint, so each path class has its own
// arrival.
//
// Spare gates are the last drivers and loads. They have no level or net until
// NetGraph connects them.
struct TimingGraph
{
  int num_scenes = 0;
  int num_aps = 0;
  int num_classes = 0;
  int num_drivers = 0;
  int num_loads = 0;
  int num_pins = 0;
  int num_endpoints = 0;
  int num_spares = 0;
  // Array sizes including space for edited nets, 0 without edits.
  size_t node_capacity = 0;
  size_t wire_capacity = 0;
  size_t load_id_capacity = 0;

  int numNetlistDrivers() const { return num_drivers - num_spares; }
  int numNetlistLoads() const { return num_loads - num_spares; }

  static constexpr bool isMax(int ap) { return ap & 1; }
  static constexpr int scene(int ap) { return ap >> 1; }
  int valuesPerPin() const { return 2 * num_aps; }

  std::vector<WaveThresholds> thresholds;  // [library][rf]
  std::vector<TimingTable> tables;
  std::vector<float> table_data;
  std::vector<ArcModel> models;

  std::vector<int> level_begin;
  std::vector<int> load_begin;
  std::vector<int> load_driver;
  std::vector<int> arc_begin;
  std::vector<int> arc_driver;
  std::vector<TimingArcData> arcs;
  std::vector<int> wire_begin;  // [load]
  std::vector<TimingWire> wires;
  std::vector<int> fanout_begin;  // [pin], arcs from a pin
  std::vector<int> fanout_arcs;
  std::vector<int> port_pin;  // source pin of an input port, else -1
  std::vector<int> driver_library;
  std::vector<float> driver_cap;  // [driver][ap][rf]

  // A net without nodes is a lumped cap.
  std::vector<int> node_begin;
  RcTrees nodes;
  std::vector<int> load_node;  // relative to node_begin

  std::vector<int> pin_library;       // [load]
  std::vector<float> pin_cap;         // [load][ap][rf]
  std::vector<float> source_slew;     // [pin - num_loads][ap][rf]
  std::vector<float> source_arrival;  // [pin - num_loads][ap][rf][class]

  std::vector<TimingEnd> ends;  // sorted by endpoint
  std::vector<int> end_begin;   // [endpoint]

  // For reporting and writing back.
  std::vector<const sta::TimingArc*> sta_arcs;
  std::vector<sta::Vertex*> driver_vertices;
  std::vector<sta::Vertex*> pin_vertices;
  std::vector<sta::Vertex*> endpoint_vertices;
  std::vector<float> end_sta_slack;
};

// Rebuild fanout_begin and fanout_arcs.
void linkFanouts(TimingGraph& graph);

TimingGraph makeTimingGraph(sta::dbSta* sta,
                            est::EstimateParasitics* estimate_parasitics,
                            utl::Logger* logger);

}  // namespace opt
