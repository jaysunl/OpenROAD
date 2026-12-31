// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#pragma once

#include <cstddef>
#include <cstdint>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "NetGraph.h"
#include "NetlistEditor.h"
#include "SiteGrid.h"
#include "Sizer.h"
#include "SizingGraph.h"
#include "SizingSteps.h"
#include "TimingGraph.h"
#include "odb/geom.h"

namespace odb {
class dbDatabase;
class dbBlock;
}  // namespace odb
namespace sta {
class dbSta;
class dbNetwork;
}  // namespace sta
namespace est {
class EstimateParasitics;
}
namespace dpl {
class Opendp;
}
namespace utl {
class Logger;
}

namespace opt {

class CellLibrary;

constexpr double kPowerWeight = 0.05;
// Hold slack target, to cover the error of the wire estimates.
constexpr float kHoldMargin = 2e-12f;
// Part of the pin slack that one move may use.
constexpr float kSlackShare = 0.6f;

struct SetupOptions
{
  bool swap_cells = true;
  bool swap_pins = true;
  bool buffer = true;  // insert and remove gates
  bool shift = true;
  bool gpu = false;
};

// Fix setup and then hold on one timing graph. The netlist is written once at
// the end.
//
// The setup objective is TNS, WNS and power relative to the start, averaged
// over the scenes.
class TimingRepair
{
 public:
  TimingRepair(odb::dbDatabase* db,
               sta::dbSta* sta,
               est::EstimateParasitics* est,
               dpl::Opendp* opendp,
               utl::Logger* logger,
               CellLibrary& lib);
  // Return false if the design is not supported.
  bool begin(const std::string& mode, const SetupOptions& options);
  void fixSetup(int max_iterations);
  void fixHold();
  void finish();

 private:
  struct SceneMetrics
  {
    double setup_wns = 0.0;
    double setup_tns = 0.0;
    double hold_wns = 0.0;
    double hold_tns = 0.0;
    int hold_ends = 0;  // with violations
    double switching = 0.0;
    double internal = 0.0;
    double leakage = 0.0;
    double slew_violation = 0.0;
    double cap_violation = 0.0;

    double dynamic() const { return switching + internal; }
  };
  using Metrics = std::vector<SceneMetrics>;

  struct Place
  {
    int row = -1;
    int site = 0;
    int width = 0;
  };
  struct Candidate
  {
    enum Kind
    {
      kCell,
      kNet,
      kShift
    };
    float gain;
    Kind kind;
    int id;  // instance or driver
  };
  // A selected move and the nets it changes.
  struct Pick
  {
    Candidate candidate;
    std::vector<int> nets;
  };
  // Moves of an iteration and the state to undo them.
  struct Batch
  {
    std::vector<Pick> picks;
    std::vector<SizingMove> moves;
    std::vector<SizingMove> undo_moves;
    std::vector<std::pair<int, Place>> old_places;
    std::vector<int> new_gates;  // instances
    std::vector<int> removed_gates;
    std::vector<int> shifted;  // instances, places are in old_places
    std::vector<odb::Point> shifts;
    double old_shift = 0.0;
    NetGraph::State net_state;
    double old_overflow = 0.0;
    int resized = 0;
    int swapped = 0;
    int inserted = 0;
    int removed = 0;
  };

  bool loadGraph();
  void initPlaces();
  void optimize(int max_iterations);
  Metrics measure();
  double objective(const Metrics& metrics) const;
  void setWeights();
  std::vector<float> endpointWeights() const;

  void setGateChoices(int first, int count);
  void addHoldDelay();
  bool isWorthwhile(const std::vector<Candidate>& candidates,
                    double need) const;
  void recoverHoldPower();
  // Undo the batch if it does not help.
  bool tryHoldBatch(Batch& batch);
  void findHoldEnds();
  double holdNeed(int scene) const;
  double holdNeed() const;
  bool isHoldMet() const;
  double firstPowerCost() const;
  void setHoldWeights(double power_cost);
  double tnsWeight(int ap) const;
  double holdValue() const;
  std::vector<float> holdWeights() const;
  std::vector<Candidate> findHoldCandidates();
  std::vector<Candidate> findRecoveryCandidates();
  bool applyWithinBudget(Batch& batch);
  bool isWithinBudget() const;
  std::vector<Candidate> dropSetupLosses(const Batch& batch,
                                         const std::vector<float>& old_slacks,
                                         bool drop_all);
  std::vector<int> drivenNets(const Candidate& candidate) const;
  bool isOnFixedPath(const Candidate& candidate) const;
  void markFixedPaths(const Candidate& candidate);
  std::vector<int> inputNets(int driver) const;
  void findHoldNets();
  void reportHold(const Batch* batch, bool accepted) const;

  std::vector<Candidate> findCandidates();
  Batch selectMoves(const std::vector<Candidate>& candidates, int count);
  bool select(const Candidate& candidate, Batch& batch);
  void applyLegal(Batch& batch);
  std::vector<uint8_t> findWorseNets(const std::vector<float>& before) const;
  bool selectCell(int inst, int choice, Batch& batch);
  bool reserveSites(int inst, int cell, Batch& batch);
  bool selectNet(int driver,
                 const NetMove& move,
                 const std::vector<int>& nets,
                 Batch& batch);
  std::vector<int> changedNets(int driver, const NetMove& move) const;
  bool insertGates(int driver, const NetMove& move, Batch& batch);
  bool removeGate(int driver, Batch& batch);
  bool shiftCell(int inst, const CellShift& shift, Batch& batch);
  // Slide cells to make space for a new gate. Row is -1 on failure.
  Place makeSpace(int driver,
                  int width,
                  const odb::Point& center,
                  Batch& batch);
  // Find slides that free more sites next to edge.
  bool findSlides(int row, int edge, int side, int need);
  bool canSlide(int driver) const;
  void markSites(int inst, bool used);
  void movePins(int inst, const odb::Point& shift);
  std::vector<int> instNets(int inst) const;
  void touchNeighbors(int inst);
  double shiftDistance(int inst) const;
  int takeSpare(GateKind kind);
  // Return false if the timing graph is full.
  bool apply(Batch& batch);
  void undo(const Batch& batch);
  void accept(const std::vector<Batch>& batches);
  void swapLoads(const SizingMove& move);
  void setPlace(int inst, const Place& place);
  void fitCell(int inst, Batch& batch);
  double overflow(int inst) const;
  void sendPlaces();

  void markFaninCone(std::vector<uint8_t>& nets) const;
  // Map each net to its source net before the batch.
  std::vector<int> oldNets() const;
  int gateLoad(int inst) const;
  int gateDriver(int inst) const;
  bool isSpare(int inst) const;

  void writeNetlist();
  void reportHeader() const;
  void report(const Batch* batch, bool accepted, const Metrics& metrics) const;

  odb::dbDatabase* db_;
  sta::dbSta* sta_;
  sta::dbNetwork* network_;
  est::EstimateParasitics* est_;
  dpl::Opendp* opendp_;
  utl::Logger* logger_;
  CellLibrary& lib_;
  NetlistEditor editor_;
  odb::dbBlock* block_ = nullptr;

  PowerData power_;
  // Power not modeled by the sizer.
  std::vector<double> other_switching_;
  std::vector<double> other_internal_;
  std::vector<double> other_leakage_;

  Metrics start_;
  Metrics hold_start_;
  Metrics metrics_;                // of the current netlist
  std::vector<float> slacks_;      // [endpoint][ap]
  std::vector<float> violations_;  // [driver][scene][kind]
  std::vector<float> start_violations_;
  SizerWeights weights_;
  SizingMoves moves_;
  std::string mode_;
  bool fix_hold_ = false;
  bool out_of_spares_ = false;
  int first_choice_ = 0;  // of the gate choices for the current phase
  int num_choices_ = 0;
  int max_distance_ = 0;  // of new gates from their best location
  bool resize_ = true;
  bool buffer_ = true;
  bool shift_ = true;
  bool gpu_ = false;
  int num_cells_ = 0;
  int iteration_ = 0;

  TimingGraph graph_;
  SizingGraph sizing_;
  std::unique_ptr<Sizer> sizer_;
  std::unique_ptr<NetGraph> nets_;
  SiteGrid grid_;

  // Instance state.
  std::vector<int> cells_;
  std::vector<int> loads_;
  std::vector<Place> places_;
  std::vector<Place> first_places_;
  std::vector<int> changed_places_;
  std::vector<int> site_insts_;  // [row][site], only for hold
  std::vector<std::pair<int, CellShift>> slides_;
  std::vector<int> spares_[2];  // free buffers and inverters
  double width_overflow_ = 0.0;
  double shift_distance_ = 0.0;  // dbu

  // Current iteration.
  std::vector<NetMove> net_moves_;
  std::vector<CellShift> shifts_;
  std::vector<uint8_t> load_splits_;
  std::vector<float> gains_;  // [inst]
  std::vector<int> choices_;
  std::vector<NetGraph::Edit> edits_;
  std::vector<int> new_drivers_;
  std::vector<int> source_drivers_;  // of the new gates
  std::vector<int> touched_;         // [inst], last selection
  std::vector<int> chosen_;          // [inst]
  std::vector<int> changed_nets_;    // [driver]
  std::vector<int> blocked_until_;   // [inst], iteration
  std::vector<int> net_blocked_until_;
  std::vector<float> net_slacks_;     // [driver][ap]
  std::vector<uint8_t> needs_delay_;  // [driver]
  std::vector<int> fixed_paths_;      // [driver], last selection
  std::vector<uint8_t> for_hold_;     // [inst]
  std::vector<uint8_t> hold_ends_;    // [endpoint][ap], had a hold violation
  double hold_value_ = 0.0;
  double setup_guard_ = 1.0;  // extra cost of setup slack
  int selection_ = 0;

  int resized_ = 0;
  int swapped_ = 0;
  int inserted_ = 0;
  int hold_inserted_ = 0;
  int removed_ = 0;
  int shifted_ = 0;
  double graph_time_ = 0.0;
  double setup_time_ = 0.0;
  double hold_time_ = 0.0;
};

}  // namespace opt
