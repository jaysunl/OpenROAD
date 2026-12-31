// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#pragma once

#include <unordered_map>
#include <vector>

#include "TimingGraph.h"
#include "sta/Scene.hh"

namespace sta {
class LibertyCell;
class LibertyPort;
class Pvt;
class TableModel;
class TimingArc;
}  // namespace sta

namespace opt {

// Add liberty tables to a timing graph.
class ModelTables
{
 public:
  ModelTables(TimingGraph& graph, const sta::SceneSeq& scenes)
      : g_(graph), scenes_(scenes)
  {
  }

  // First model of an arc. There is one per analysis point.
  int gateModels(const sta::TimingArc* arc);
  // Table index, or -1 if not supported.
  int addTable(const sta::TableModel* model,
               const sta::LibertyCell* cell,
               const sta::Pvt* pvt);
  // Average internal energy of an output over all inputs and states.
  int energyTable(const sta::LibertyCell* cell, const sta::LibertyPort* port);
  int skipped() const { return skipped_; }

 private:
  TimingGraph& g_;
  sta::SceneSeq scenes_;
  std::unordered_map<const sta::TimingArc*, int> arc_models_;
  std::unordered_map<const sta::TableModel*, int> table_ids_;
  int skipped_ = 0;
};

}  // namespace opt
