// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#pragma once

#include <cstddef>
#include <vector>

#include "TimingGraph.h"

namespace opt {

// Loads that left their first net and gates that were added to it. Gates of a
// level are updated after its netlist drivers, by depth. Loads of the netlist
// drivers have depth 0.
struct EditedLevel
{
  struct Range
  {
    int begin = 0;
    int end = 0;
  };
  int level;
  int depth;
  Range drivers;
  Range arcs;
  Range wires;
  Range loads;
};

// Net changes for a timer. New load ids, wires and nodes go to the unused part
// of their arrays.
struct GraphPatch
{
  std::vector<int> nets;
  std::vector<NetRange> net_ranges;
  std::vector<int> loads;
  std::vector<LoadLink> links;
  size_t load_id_begin = 0;
  std::vector<int> load_ids;
  size_t wire_begin = 0;
  std::vector<TimingWire> wires;
  size_t node_begin = 0;
  std::vector<int> node_drivers;
  RcTrees nodes;

  std::vector<EditedLevel> levels;  // sorted by level and depth
  std::vector<int> items;
};

}  // namespace opt
