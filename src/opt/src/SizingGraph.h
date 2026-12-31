// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#pragma once

#include <cstdint>
#include <unordered_map>
#include <vector>

#include "TimingGraph.h"

namespace odb {
class dbInst;
}
namespace sta {
class dbSta;
class Instance;
class LibertyCell;
class LibertyPort;
class Pin;
}  // namespace sta

namespace opt {

class CellLibrary;

// Cells with the same ports and timing arcs. Arcs are numbered by slot.
struct CellFamily
{
  int num_cells;
  int num_slots;
  int num_inputs;
  int num_outputs;
  int cell_begin;   // first cell
  int model_begin;  // slot_models[model_begin + cell * num_slots + slot]
  int slot_begin;   // slot_inputs[slot_begin + slot]
  int cap_begin;    // input_caps[(cap_begin + cell * num_inputs + in) * values]
  int out_begin;    // out_begin + cell * num_outputs + out, for energy_tables
                    // and max_caps
  int pair_begin;   // swap_pairs
};

// Logically equivalent inputs.
struct SwapPair
{
  int input1;
  int input2;
};

// A cell of the family, or swap pair -choice - 1 if negative.
struct SizingMove
{
  int inst;
  int choice;
};

enum class GateKind : uint8_t
{
  kOther,
  kBuffer,
  kInverter
};

// A buffer or an inverter pair.
struct GateChoice
{
  int cells[2];  // of the families of the spare gates, second is -1 for buffers
};

// Sizing choices of a timing graph and their power and limits.
struct SizingGraph
{
  int num_insts = 0;

  std::vector<CellFamily> families;
  std::vector<int> slot_models;    // index of TimingGraph::models
  std::vector<int> slot_inputs;    // -1 for arcs from an output
  std::vector<float> input_caps;   // [family cell input][ap][rf]
  std::vector<int> energy_tables;  // [family cell output][scene]
  std::vector<float> max_caps;     // [family cell output][scene]
  std::vector<SwapPair> swap_pairs;
  std::vector<float> cell_leakage;  // [cell][scene]
  std::vector<float> cell_width;    // [cell], sites
  std::vector<sta::LibertyCell*> cells;

  std::vector<int> inst_family;
  std::vector<int> inst_cell;  // of the family
  std::vector<int> inst_load_begin;
  std::vector<int> inst_loads;  // load of each input, or -1
  std::vector<int> inst_driver_begin;
  std::vector<int> inst_drivers;    // driver of each output, or -1
  std::vector<float> inst_leakage;  // [inst][scene] / cell_leakage
  std::vector<odb::dbInst*> insts;
  std::vector<int> arc_slots;     // [arc], -1 for arcs of fixed cells
  std::vector<SizingMove> moves;  // sorted by instance
  std::vector<int> move_begin;    // [inst]

  // Spare gates are the last instances, drivers and loads. Buffers come before
  // inverters.
  int num_spare_buffers = 0;
  int num_spare_inverters = 0;
  std::vector<GateChoice> gate_choices;
  std::vector<int> choice_width;  // sites
  int num_setup_choices = 0;      // the others are for hold
  float slew_factor = 0.0f;       // slew of a wire, from its elmore delay
  std::vector<GateKind> inst_kind;
  std::vector<uint8_t> net_editable;  // [driver]
  std::vector<uint8_t> net_complete;  // [driver], has all pins as loads
  std::vector<uint8_t> load_movable;  // [load]

  std::vector<int> driver_inst;        // -1 for fixed drivers
  std::vector<int> load_inst;          // -1 for fixed loads
  std::vector<float> switch_power;     // [driver][scene], per farad of load
  std::vector<float> driver_density;   // [driver][scene], transitions / s
  std::vector<int> driver_max_fanout;  // [driver]
  std::vector<float> driver_max_cap;   // [driver][scene]
  std::vector<float> load_max_slew;    // [load][scene]
  std::vector<float> driver_max_slew;  // [driver][scene]
};

// Power from STA before optimization.
struct PowerData
{
  int num_scenes = 0;             // 0 until it is loaded
  std::vector<double> switching;  // [scene], of the design
  std::vector<double> internal;
  std::vector<double> leakage;
  std::unordered_map<const sta::Pin*, std::vector<float>> density;
  // Relative to the average leakage of the cell.
  std::unordered_map<const odb::dbInst*, std::vector<float>> leakage_ratio;
};

struct SizingMoves
{
  bool swap_cells = true;
  bool swap_pins = true;
  bool buffer = true;
  bool shift = true;
};

// Add the tables of all cell choices and the spare gates to graph. Power is
// only loaded if it is empty.
SizingGraph makeSizingGraph(sta::dbSta* sta,
                            CellLibrary& library,
                            TimingGraph& graph,
                            PowerData& power,
                            const SizingMoves& moves);

}  // namespace opt
