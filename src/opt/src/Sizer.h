// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#pragma once

#include <cstdint>
#include <memory>
#include <vector>

#include "SizingGraph.h"
#include "Timer.h"

namespace opt {

struct CellShift;
struct NetMove;
struct PowerSums;
struct SiteView;

// Objective weights.
struct SizerWeights
{
  std::vector<float> switching;  // [scene], per watt
  std::vector<float> internal;
  std::vector<float> leakage;
  std::vector<float> slew;   // per second over the limit
  std::vector<float> cap;    // per farad over the limit
  std::vector<float> guard;  // [ap], per second of an endpoint
  float width = 0.0f;        // per site of a cell that does not fit
  float shift = 0.0f;        // per dbu that a cell moves
};

// Wire RC for new gates, per dbu.
struct WireData
{
  std::vector<float> res;  // [scene]
  std::vector<float> cap;
  int max_distance = 0;  // of a new gate from its best location
};

// Placement changes for the sizer.
struct PlacePatch
{
  std::vector<int> insts;
  std::vector<int> rows;
  std::vector<int> sites;
  std::vector<float> widths;  // sites that the instance can use
  std::vector<int> grid;      // indices of SiteView::used
  std::vector<uint8_t> used;
};

// Timer that also scores and applies sizing moves.
class Sizer : public Timer
{
 public:
  Sizer(const TimingGraph& graph, const SizingGraph& sizing)
      : Timer(graph), sizing_(sizing)
  {
  }

  virtual void setWeights(const SizerWeights& weights) = 0;
  // Part of the pin slack that one move may use.
  virtual void setSlackShare(float share) = 0;
  // Score the next moves for hold, up to a slack of margin.
  virtual void fixHold(float margin, int max_distance) = 0;
  // Range of SizingGraph::gate_choices for new gates.
  virtual void setGateChoices(int first, int count) = 0;
  // Find the best move of each instance. The gain is 0 if none helps.
  virtual void findMoves(std::vector<float>& gains, std::vector<int>& choices)
      = 0;
  virtual void setWires(const WireData& wires) = 0;
  // Best buffer insertion or removal for each driver.
  virtual std::vector<NetMove> findNetMoves() = 0;
  // Load sides of the splits in the last findNetMoves.
  virtual std::vector<uint8_t> loadSplits() = 0;
  // Best shift of each instance.
  virtual std::vector<CellShift> findShifts() = 0;
  virtual void setSites(const SiteView& sites) = 0;
  // Reference locations for the displacement.
  virtual void setFirstPlaces(const std::vector<int>& rows,
                              const std::vector<int>& sites)
      = 0;
  virtual void place(const PlacePatch& patch) = 0;
  // Switching activity of new gates, [i][scene].
  virtual void setActivity(const std::vector<int>& drivers,
                           const std::vector<float>& switch_power,
                           const std::vector<float>& density)
      = 0;
  virtual void applyMoves(const std::vector<SizingMove>& moves) = 0;
  // Power and violations per scene at the last update.
  virtual std::vector<PowerSums> power() = 0;
  // Slew, cap and fanout violations, [driver][scene][kind].
  virtual std::vector<float> violations() = 0;
  // Worst slack of each driver, [driver][ap]. Hold slacks do not include the
  // margin.
  virtual std::vector<float> netSlacks() = 0;

  const SizingGraph& sizing() const { return sizing_; }

 protected:
  const SizingGraph& sizing_;
};

std::unique_ptr<Sizer> makeSizerCpu(const TimingGraph& graph,
                                    const SizingGraph& sizing,
                                    int threads);
// Return nullptr without a usable GPU or ENABLE_OPT_CUDA.
std::unique_ptr<Sizer> makeSizerCuda(const TimingGraph& graph,
                                     const SizingGraph& sizing);

}  // namespace opt
