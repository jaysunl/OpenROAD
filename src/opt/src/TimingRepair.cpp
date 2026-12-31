// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include "TimingRepair.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <memory>
#include <numeric>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "CellLibrary.h"
#include "SizingSteps.h"
#include "TimerKernels.h"
#include "TimingGraph.h"
#include "db_sta/dbNetwork.hh"
#include "db_sta/dbSta.hh"
#include "dpl/Opendp.h"
#include "est/EstimateParasitics.h"
#include "odb/db.h"
#include "sta/Graph.hh"
#include "sta/Liberty.hh"
#include "sta/Scene.hh"
#include "utl/Logger.h"

namespace opt {

namespace {

using Clock = std::chrono::steady_clock;

double secondsSince(const Clock::time_point& start)
{
  return std::chrono::duration<double>(Clock::now() - start).count();
}

// Score weights relative to TNS and WNS, which are 1.
constexpr double kDrvWeight = 0.1;
constexpr double kMoveWeight = 0.05;
// Weight of hold TNS during setup fixing. Hold is fixed later.
constexpr double kHoldWeight = 0.25;
// Reference for the average displacement.
constexpr double kDisplacementUm = 0.007;
// Cells pushed when a neighbor grows by one site.
constexpr double kPushedCells = 3.0;

constexpr float kSmoothing = 5e-12f;
// Width of the soft minimum for WNS, relative to WNS.
constexpr double kWnsWidth = 0.06;

// Fraction of the moves to take, and how much worse the objective may get
// before going back to the best state.
constexpr int kIterations = 150;
constexpr double kFraction = 0.3;
constexpr double kMinFraction = 0.002;
constexpr double kTolerance = 0.05;
constexpr double kMinTolerance = 0.002;
constexpr double kShrink = 0.7;
constexpr int kPatience = 8;
constexpr int kMoveDelay = 3;  // iterations between moves of a cell or net

// Retries of a batch without the moves that violate limits.
constexpr int kLimitRetries = 5;
// Allowed degradation of nets that already violate, so noise does not block the
// moves before them.
constexpr float kViolationSlack = 0.002f;

constexpr double kMaxGateMoveUm = 3.0;

}  // namespace

TimingRepair::TimingRepair(odb::dbDatabase* db,
                           sta::dbSta* sta,
                           est::EstimateParasitics* est,
                           dpl::Opendp* opendp,
                           utl::Logger* logger,
                           CellLibrary& lib)
    : db_(db),
      sta_(sta),
      network_(sta->getDbNetwork()),
      est_(est),
      opendp_(opendp),
      logger_(logger),
      lib_(lib),
      editor_(network_)
{
}

bool TimingRepair::begin(const std::string& mode, const SetupOptions& options)
{
  block_ = db_->getChip()->getBlock();
  editor_.setBlock(block_);
  mode_ = mode;
  power_ = {};
  iteration_ = 0;
  resized_ = swapped_ = inserted_ = hold_inserted_ = removed_ = shifted_ = 0;
  if (est_->getParasiticsSrc() == est::ParasiticsSrc::kNone) {
    est_->estimateParasitics(est::ParasiticsSrc::kPlacement);
  }
  lib_.init();
  est::IncrementalParasiticsGuard guard(est_);
  // Hold fixing always needs spare gates.
  moves_ = {.swap_cells = options.swap_cells,
            .swap_pins = options.swap_pins,
            .buffer = true,
            .shift = options.shift};
  resize_ = options.swap_cells || options.swap_pins;
  buffer_ = options.buffer;
  shift_ = options.shift;
  gpu_ = options.gpu;
  const Clock::time_point start = Clock::now();
  const bool loaded = loadGraph();
  graph_time_ = secondsSince(start);
  return loaded;
}

void TimingRepair::fixSetup(int max_iterations)
{
  const Clock::time_point start = Clock::now();
  reportHeader();
  report(nullptr, true, metrics_);
  optimize(max_iterations > 0 ? max_iterations : kIterations);
  setup_time_ = secondsSince(start);
}

void TimingRepair::finish()
{
  const Clock::time_point start = Clock::now();
  est::IncrementalParasiticsGuard guard(est_);
  sizer_.reset();
  writeNetlist();
  nets_.reset();
  opendp_->detailedPlacementQuiet();
  guard.update();
  sta_->findDelays();
  const double write_time = secondsSince(start);

  if (out_of_spares_) {
    logger_->warn(utl::OPT, 33, "Not all new gates fit in the timing graph.");
  }
  logger_->info(utl::OPT, 24, "Changed the size or VT of {} cells.", resized_);
  logger_->info(utl::OPT, 26, "Swapped pins of {} cells.", swapped_);
  logger_->info(utl::OPT,
                28,
                "Inserted {} and removed {} buffers and inverters.",
                inserted_,
                removed_);
  logger_->info(utl::OPT,
                32,
                "Inserted {} buffers and inverters for hold.",
                hold_inserted_);
  logger_->info(utl::OPT, 31, "Moved {} cells.", shifted_);
  logger_->info(utl::OPT,
                29,
                "Runtime: timing graph {:.2f} s, setup moves {:.2f} s, hold "
                "moves {:.2f} s, netlist {:.2f} s.",
                graph_time_,
                setup_time_,
                hold_time_,
                write_time);
}

bool TimingRepair::loadGraph()
{
  est_->updateParasitics();
  graph_ = makeTimingGraph(sta_, est_, logger_);
  if (graph_.num_classes > kMaxClasses) {
    logger_->warn(utl::OPT,
                  12,
                  "Skipping timing fixing, the design has more than {} path "
                  "classes.",
                  kMaxClasses);
    return false;
  }
  sizing_ = makeSizingGraph(sta_, lib_, graph_, power_, moves_);
  sizer_.reset();
  if (gpu_) {
    sizer_ = makeSizerCuda(graph_, sizing_);
    if (sizer_ == nullptr) {
      logger_->warn(utl::OPT, 35, "No usable GPU found, using the CPU.");
    }
  }
  const bool gpu = sizer_ != nullptr;
  if (!gpu) {
    sizer_ = makeSizerCpu(graph_, sizing_, sta_->threadCount());
  }
  sizer_->setSmoothing(kSmoothing);
  sizer_->setSlackShare(kSlackShare);
  nets_ = std::make_unique<NetGraph>(sta_, est_, graph_, sta_->threadCount());
  initPlaces();
  touched_.assign(sizing_.num_insts, 0);
  chosen_.assign(sizing_.num_insts, 0);
  blocked_until_.assign(sizing_.num_insts, 0);
  for_hold_.assign(sizing_.num_insts, 0);
  fix_hold_ = false;
  out_of_spares_ = false;
  first_choice_ = 0;
  changed_nets_.assign(graph_.num_drivers, 0);
  net_blocked_until_.assign(graph_.num_drivers, 0);
  selection_ = 0;

  const int scenes = graph_.num_scenes;
  other_switching_.assign(scenes, 0.0);
  other_internal_ = other_leakage_ = other_switching_;
  width_overflow_ = shift_distance_ = 0.0;
  num_cells_ = graph_.numNetlistDrivers();
  metrics_ = measure();
  start_violations_ = violations_;
  for (int scene = 0; scene < scenes; scene++) {
    SceneMetrics& m = metrics_[scene];
    other_switching_[scene] = power_.switching[scene] - m.switching;
    other_internal_[scene] = power_.internal[scene] - m.internal;
    other_leakage_[scene] = power_.leakage[scene] - m.leakage;
    m.switching = power_.switching[scene];
    m.internal = power_.internal[scene];
    m.leakage = power_.leakage[scene];
  }
  start_ = metrics_;
  setWeights();
  logger_->info(utl::OPT,
                23,
                "Timing fixing runs on the {} with {} sizable cells and {} "
                "sizing moves.",
                gpu ? "GPU" : "CPU",
                sizing_.num_insts - graph_.num_spares,
                sizing_.moves.size());
  return true;
}

void TimingRepair::initPlaces()
{
  cells_ = sizing_.inst_cell;
  loads_ = sizing_.inst_loads;
  places_.assign(sizing_.num_insts, {});
  changed_places_.clear();
  grid_.build(block_);
  const int spacing = grid_.view().spacing;
  const int first_spare = sizing_.num_insts - graph_.num_spares;
  for (int i = 0; i < first_spare; i++) {
    const odb::Rect box = sizing_.insts[i]->getBBox()->getBox();
    const SiteView::Place place = grid_.place(box);
    setPlace(i, {place.row, place.site, box.dx() / spacing});
  }
  spares_[0].clear();
  spares_[1].clear();
  for (int i = sizing_.num_insts - 1; i >= first_spare; i--) {
    spares_[sizing_.inst_kind[i] == GateKind::kInverter].push_back(i);
  }
  first_places_ = places_;
  std::vector<int> rows;
  std::vector<int> sites;
  for (const Place& place : places_) {
    rows.push_back(place.row);
    sites.push_back(place.site);
  }
  sizer_->setFirstPlaces(rows, sites);
  sizer_->setSites(grid_.view());
  sendPlaces();
  WireData wires;
  for (int scene = 0; scene < graph_.num_scenes; scene++) {
    wires.res.push_back(nets_->rcTrees().unitRes(scene));
    wires.cap.push_back(nets_->rcTrees().unitCap(scene));
  }
  max_distance_ = kMaxGateMoveUm * block_->getDbUnitsPerMicron();
  wires.max_distance = max_distance_;
  sizer_->setWires(wires);
}

////////////////////////////////////////////////////////////////

TimingRepair::Metrics TimingRepair::measure()
{
  Sizer& sizer = *sizer_;
  const TimingGraph& graph = graph_;
  sizer.update();
  slacks_ = sizer.endpointSlacks();
  violations_ = sizer.violations();
  const std::vector<PowerSums> power = sizer.power();
  Metrics metrics(graph.num_scenes);
  for (int ap = 0; ap < graph.num_aps; ap++) {
    double tns = 0.0;
    float wns = 0.0f;
    int ends = 0;
    for (size_t i = ap; i < slacks_.size(); i += graph.num_aps) {
      tns += std::min(slacks_[i], 0.0f);
      wns = std::min(wns, slacks_[i]);
      ends += slacks_[i] < 0.0f;
    }
    SceneMetrics& m = metrics[TimingGraph::scene(ap)];
    if (TimingGraph::isMax(ap)) {
      m.setup_tns = tns;
      m.setup_wns = wns;
    } else {
      m.hold_tns = tns;
      m.hold_wns = wns;
      m.hold_ends = ends;
    }
  }
  for (int scene = 0; scene < graph.num_scenes; scene++) {
    SceneMetrics& m = metrics[scene];
    m.switching = power[scene].switching;
    m.internal = power[scene].internal;
    m.leakage = power[scene].leakage;
    m.slew_violation = power[scene].slew_violation;
    m.cap_violation = power[scene].cap_violation;
    m.switching += other_switching_[scene];
    m.internal += other_internal_[scene];
    m.leakage += other_leakage_[scene];
  }
  return metrics;
}

double TimingRepair::objective(const Metrics& metrics) const
{
  auto ratio = [](double value, double start) {
    return start != 0.0 ? (value - start) / std::abs(start) : 0.0;
  };
  double sum = 0.0;
  for (size_t i = 0; i < metrics.size(); i++) {
    const SceneMetrics& m = metrics[i];
    const SceneMetrics& s = start_[i];
    sum += ratio(m.setup_tns, s.setup_tns) + ratio(m.setup_wns, s.setup_wns)
           - kPowerWeight
                 * (ratio(m.dynamic(), s.dynamic())
                    + ratio(m.leakage, s.leakage))
           - kDrvWeight
                 * (ratio(m.slew_violation, s.slew_violation)
                    + ratio(m.cap_violation, s.cap_violation));
    if (s.setup_tns != 0.0) {
      sum += kHoldWeight * (m.hold_tns - s.hold_tns) / std::abs(s.setup_tns);
    }
  }
  return sum / metrics.size() - weights_.width * width_overflow_
         - weights_.shift * shift_distance_;
}

void TimingRepair::setWeights()
{
  const double scenes = start_.size();
  auto weight = [&](double factor, double start) {
    return static_cast<float>(start != 0.0 ? factor / std::abs(start) / scenes
                                           : 0.0);
  };
  SizerWeights& w = weights_;
  w = {};
  for (const SceneMetrics& s : start_) {
    w.switching.push_back(weight(kPowerWeight, s.dynamic()));
    w.internal.push_back(weight(kPowerWeight, s.dynamic()));
    w.leakage.push_back(weight(kPowerWeight, s.leakage));
    w.slew.push_back(weight(kDrvWeight, s.slew_violation));
    w.cap.push_back(weight(kDrvWeight, s.cap_violation));
    w.guard.push_back(weight(kHoldWeight, s.setup_tns));
    w.guard.push_back(weight(1.0, s.setup_tns));
  }
  w.shift = kMoveWeight / block_->getDbUnitsPerMicron()
            / (kDisplacementUm * num_cells_);
  w.width = kPushedCells * grid_.view().spacing * w.shift;
  sizer_->setWeights(w);
}

// Use a soft minimum for WNS so that all near-critical endpoints improve.
std::vector<float> TimingRepair::endpointWeights() const
{
  const Metrics& metrics = metrics_;
  const int aps = 2 * metrics.size();
  std::vector<float> weights(slacks_.size(), 0.0f);
  for (int ap = 0; ap < aps; ap++) {
    const SceneMetrics& s = start_[TimingGraph::scene(ap)];
    const SceneMetrics& m = metrics[TimingGraph::scene(ap)];
    if (s.setup_tns == 0.0) {
      continue;
    }
    const bool is_max = TimingGraph::isMax(ap);
    const double tns_weight
        = (is_max ? 1.0 : kHoldWeight) / std::abs(s.setup_tns) / metrics.size();
    for (size_t i = ap; i < slacks_.size(); i += aps) {
      if (slacks_[i] < 0.0f) {
        weights[i] = tns_weight;
      }
    }
    if (is_max && m.setup_wns < 0.0) {
      const double width = std::max(kWnsWidth * std::abs(m.setup_wns), 1e-12);
      double sum = 0.0;
      for (size_t i = ap; i < slacks_.size(); i += aps) {
        sum += std::exp((m.setup_wns - slacks_[i]) / width);
      }
      const double wns_weight = 1.0 / std::abs(s.setup_wns) / metrics.size();
      for (size_t i = ap; i < slacks_.size(); i += aps) {
        weights[i]
            += wns_weight * std::exp((m.setup_wns - slacks_[i]) / width) / sum;
      }
    }
  }
  return weights;
}

////////////////////////////////////////////////////////////////

void TimingRepair::optimize(int max_iterations)
{
  double fraction = kFraction;
  double tolerance = kTolerance;
  double best = objective(metrics_);
  int since_best = 0;
  std::vector<Batch> batches;  // since the best state
  auto restoreBest = [&] {
    if (batches.empty()) {
      return;
    }
    while (!batches.empty()) {
      undo(batches.back());
      batches.pop_back();
    }
    metrics_ = measure();
  };
  for (int i = 0; i < max_iterations && fraction > kMinFraction; i++) {
    if (nets_->isAlmostFull()) {
      restoreBest();
      nets_->commit();
    }
    sizer_->findGradients(endpointWeights());
    const std::vector<Candidate> candidates = findCandidates();
    Batch batch
        = selectMoves(candidates, std::ceil(fraction * candidates.size()));
    if (batch.picks.empty()) {
      break;
    }
    iteration_++;
    applyLegal(batch);
    const double value = objective(metrics_);
    report(&batch, value > best, metrics_);
    batches.push_back(std::move(batch));
    if (value > best) {
      best = value;
      accept(batches);
      batches.clear();
      since_best = 0;
      continue;
    }
    since_best++;
    if (since_best >= kPatience || value < best - tolerance) {
      restoreBest();
      fraction *= kShrink;
      tolerance = std::max(tolerance * kShrink, kMinTolerance);
      since_best = 0;
    }
  }
  restoreBest();
}

// Gains are estimates, so check the limits with the new timing. Undo moves on
// nets that got worse, then also the ones before them, which set their input
// slews.
void TimingRepair::applyLegal(Batch& batch)
{
  const std::vector<float> before = violations_;
  for (int i = 0;; i++) {
    while (!apply(batch)) {
      std::vector<Candidate> half;
      for (size_t j = 0; j < batch.picks.size() / 2; j++) {
        half.push_back(batch.picks[j].candidate);
      }
      undo(batch);
      batch = selectMoves(half, half.size());
    }
    metrics_ = measure();
    if (batch.picks.empty()) {
      return;
    }
    std::vector<uint8_t> worse = findWorseNets(before);
    if (std::ranges::find(worse, 1) == worse.end()) {
      return;
    }
    if (i == kLimitRetries) {
      markFaninCone(worse);
    }
    for (int level = 0; level < i; level++) {
      const std::vector<uint8_t> nets = worse;
      for (int driver = 0; driver < graph_.num_drivers; driver++) {
        const int inst = sizing_.driver_inst[driver];
        if (nets[driver] && inst >= 0) {
          for (const int net : instNets(inst)) {
            worse[net] = 1;
          }
        }
      }
    }
    std::vector<Candidate> kept;
    for (const Pick& pick : batch.picks) {
      if (i <= kLimitRetries && std::ranges::none_of(pick.nets, [&](int net) {
            return worse[net];
          })) {
        kept.push_back(pick.candidate);
      }
    }
    undo(batch);
    batch = selectMoves(kept, kept.size());
  }
}

void TimingRepair::markFaninCone(std::vector<uint8_t>& nets) const
{
  std::vector<int> stack;
  for (int driver = 0; driver < graph_.num_drivers; driver++) {
    if (nets[driver]) {
      stack.push_back(driver);
    }
  }
  while (!stack.empty()) {
    const int inst = sizing_.driver_inst[stack.back()];
    stack.pop_back();
    if (inst < 0) {
      continue;
    }
    for (const int net : instNets(inst)) {
      if (!nets[net]) {
        nets[net] = 1;
        stack.push_back(net);
      }
    }
  }
}

std::vector<int> TimingRepair::oldNets() const
{
  std::vector<int> old_net(graph_.num_drivers);
  std::iota(old_net.begin(), old_net.end(), 0);
  for (size_t i = 0; i < new_drivers_.size(); i++) {
    old_net[new_drivers_[i]] = source_drivers_[i];
  }
  return old_net;
}

std::vector<uint8_t> TimingRepair::findWorseNets(
    const std::vector<float>& before) const
{
  constexpr float kNoise = 1e-4f;
  const size_t values = violations_.size() / graph_.num_drivers;
  const std::vector<int> old_net = oldNets();
  std::vector<uint8_t> worse(graph_.num_drivers, 0);
  for (int driver = 0; driver < graph_.num_drivers; driver++) {
    for (size_t i = 0; i < values; i++) {
      const size_t old_index = old_net[driver] * values + i;
      const float old_value = before[old_index];
      const float start_value = start_violations_[old_index];
      const float allowed
          = start_value > 0.0f ? start_value + kViolationSlack : 0.0f;
      worse[driver] |= violations_[driver * values + i]
                       > std::max(old_value * (1.0f + kNoise), allowed);
    }
  }
  return worse;
}

std::vector<TimingRepair::Candidate> TimingRepair::findCandidates()
{
  gains_.assign(sizing_.num_insts, 0.0f);
  choices_.assign(sizing_.num_insts, 0);
  if (resize_) {
    sizer_->findMoves(gains_, choices_);
  }
  net_moves_.clear();
  if (graph_.num_spares > 0 && (buffer_ || fix_hold_)) {
    net_moves_ = sizer_->findNetMoves();
    load_splits_ = sizer_->loadSplits();
  }

  shifts_.clear();
  const bool shift = shift_ && !fix_hold_;
  if (shift) {
    shifts_ = sizer_->findShifts();
  }

  std::vector<Candidate> candidates;
  for (int i = 0; i < sizing_.num_insts; i++) {
    if (blocked_until_[i] > iteration_) {
      continue;
    }
    if (gains_[i] > 0.0f) {
      candidates.push_back({gains_[i], Candidate::kCell, i});
    }
    if (shift && shifts_[i].gain > 0.0f) {
      candidates.push_back({shifts_[i].gain, Candidate::kShift, i});
    }
  }
  for (int i = 0; i < static_cast<int>(net_moves_.size()); i++) {
    if (net_moves_[i].gain > 0.0f && net_blocked_until_[i] <= iteration_) {
      candidates.push_back({net_moves_[i].gain, Candidate::kNet, i});
    }
  }
  std::ranges::sort(candidates, [](const Candidate& a, const Candidate& b) {
    return std::tuple(-a.gain, a.kind, a.id)
           < std::tuple(-b.gain, b.kind, b.id);
  });

  return candidates;
}

// Pick moves by gain, but not on neighbors because their gains depend on each
// other.
TimingRepair::Batch TimingRepair::selectMoves(
    const std::vector<Candidate>& candidates,
    int count)
{
  selection_++;
  edits_.clear();
  new_drivers_.clear();
  source_drivers_.clear();
  Batch batch;
  batch.net_state = nets_->state();
  batch.old_overflow = width_overflow_;
  batch.old_shift = shift_distance_;
  for (const Candidate& candidate : candidates) {
    if (static_cast<int>(batch.picks.size()) >= count) {
      break;
    }
    select(candidate, batch);
  }
  return batch;
}

bool TimingRepair::select(const Candidate& candidate, Batch& batch)
{
  const int id = candidate.id;
  if (fix_hold_ && isOnFixedPath(candidate)) {
    return false;
  }
  const size_t first_new = new_drivers_.size();
  const size_t first_shifted = batch.shifted.size();
  std::vector<int> nets;
  if (candidate.kind == Candidate::kNet) {
    nets = changedNets(id, net_moves_[id]);
    if (!selectNet(id, net_moves_[id], nets, batch)) {
      return false;
    }
    nets.insert(
        nets.end(), new_drivers_.begin() + first_new, new_drivers_.end());
    for (size_t i = first_shifted; i < batch.shifted.size(); i++) {
      const std::vector<int> shifted_nets = instNets(batch.shifted[i]);
      nets.insert(nets.end(), shifted_nets.begin(), shifted_nets.end());
    }
  } else {
    if (!(candidate.kind == Candidate::kCell
              ? selectCell(id, choices_[id], batch)
              : shiftCell(id, shifts_[id], batch))) {
      return false;
    }
    nets = instNets(id);
  }
  if (fix_hold_) {
    markFixedPaths(candidate);
  }
  batch.picks.push_back({candidate, std::move(nets)});
  return true;
}

bool TimingRepair::selectCell(int inst, int choice, Batch& batch)
{
  if (touched_[inst] == selection_ || chosen_[inst] == selection_) {
    return false;
  }
  if (fix_hold_ && choice >= 0 && !reserveSites(inst, choice, batch)) {
    return false;
  }
  chosen_[inst] = selection_;
  batch.moves.push_back({inst, choice});
  (choice >= 0 ? batch.resized : batch.swapped)++;
  blocked_until_[inst] = iteration_ + 1 + kMoveDelay;
  touchNeighbors(inst);
  return true;
}

// Reserve the sites so new gates in the batch do not take them.
bool TimingRepair::reserveSites(int inst, int cell, Batch& batch)
{
  const CellFamily& family = sizing_.families[sizing_.inst_family[inst]];
  const int width = sizing_.cell_width[family.cell_begin + cell];
  const Place place = places_[inst];
  const int extra = width - place.width;
  if (place.row < 0 || extra <= 0) {
    return true;
  }
  if (!grid_.view().isFree(place.row, place.site + place.width, extra)) {
    return false;
  }
  width_overflow_ -= overflow(inst);
  batch.old_places.emplace_back(inst, place);
  grid_.mark(place.row, place.site + place.width, extra, true);
  setPlace(inst, {place.row, place.site, width});
  width_overflow_ += overflow(inst);
  return true;
}

void TimingRepair::touchNeighbors(int inst)
{
  for (int i = sizing_.inst_load_begin[inst];
       i < sizing_.inst_load_begin[inst + 1];
       i++) {
    if (loads_[i] >= 0) {
      const int from = sizing_.driver_inst[nets_->driver(loads_[i])];
      if (from >= 0) {
        touched_[from] = selection_;
      }
    }
  }
  for (int i = sizing_.inst_driver_begin[inst];
       i < sizing_.inst_driver_begin[inst + 1];
       i++) {
    const int driver = sizing_.inst_drivers[i];
    if (driver < 0) {
      continue;
    }
    for (int j = 0; j < nets_->loadCount(driver); j++) {
      const int to = sizing_.load_inst[nets_->load(driver, j)];
      if (to >= 0) {
        touched_[to] = selection_;
      }
    }
  }
}

std::vector<int> TimingRepair::instNets(int inst) const
{
  std::vector<int> nets;
  for (int i = sizing_.inst_load_begin[inst];
       i < sizing_.inst_load_begin[inst + 1];
       i++) {
    if (loads_[i] >= 0) {
      nets.push_back(nets_->driver(loads_[i]));
    }
  }
  for (int i = sizing_.inst_driver_begin[inst];
       i < sizing_.inst_driver_begin[inst + 1];
       i++) {
    if (sizing_.inst_drivers[i] >= 0) {
      nets.push_back(sizing_.inst_drivers[i]);
    }
  }
  std::ranges::sort(nets);
  nets.erase(std::unique(nets.begin(), nets.end()), nets.end());
  return nets;
}

bool TimingRepair::shiftCell(int inst, const CellShift& shift, Batch& batch)
{
  if (touched_[inst] == selection_ || chosen_[inst] == selection_) {
    return false;
  }
  const std::vector<int> nets = instNets(inst);
  if (std::ranges::any_of(
          nets, [&](int net) { return changed_nets_[net] == selection_; })) {
    return false;
  }
  const CellFamily& family = sizing_.families[sizing_.inst_family[inst]];
  const int width = sizing_.cell_width[family.cell_begin + cells_[inst]];
  const Place old_place = places_[inst];
  grid_.mark(old_place.row, old_place.site, old_place.width, false);
  if (!grid_.view().isFree(shift.row, shift.site, width)) {
    grid_.mark(old_place.row, old_place.site, old_place.width, true);
    return false;
  }
  batch.old_places.emplace_back(inst, old_place);
  width_overflow_ -= overflow(inst);
  shift_distance_ -= shiftDistance(inst);
  grid_.mark(shift.row, shift.site, width, true);
  setPlace(inst, {shift.row, shift.site, width});
  shift_distance_ += shiftDistance(inst);
  const odb::Point from = grid_.center(old_place.row, old_place.site, width);
  const odb::Point to = grid_.center(shift.row, shift.site, width);
  const odb::Point distance(to.x() - from.x(), to.y() - from.y());
  movePins(inst, distance);
  batch.shifted.push_back(inst);
  batch.shifts.push_back(distance);

  chosen_[inst] = selection_;
  blocked_until_[inst] = iteration_ + 1 + kMoveDelay;
  touchNeighbors(inst);
  for (const int net : nets) {
    changed_nets_[net] = selection_;
    edits_.push_back({net, nets_->loads(net)});
  }
  return true;
}

void TimingRepair::movePins(int inst, const odb::Point& shift)
{
  for (int i = sizing_.inst_load_begin[inst];
       i < sizing_.inst_load_begin[inst + 1];
       i++) {
    if (loads_[i] >= 0) {
      nets_->moveLoad(loads_[i], shift.x(), shift.y());
    }
  }
  for (int i = sizing_.inst_driver_begin[inst];
       i < sizing_.inst_driver_begin[inst + 1];
       i++) {
    const int driver = sizing_.inst_drivers[i];
    if (driver < 0) {
      continue;
    }
    nets_->moveDriver(driver, shift.x(), shift.y());
    // An output can also be its own load.
    for (const int load : nets_->loads(driver)) {
      if (load < graph_.numNetlistLoads()
          && graph_.pin_vertices[load] == graph_.driver_vertices[driver]) {
        nets_->moveLoad(load, shift.x(), shift.y());
      }
    }
  }
}

// Distance from the original location. New gates do not count.
double TimingRepair::shiftDistance(int inst) const
{
  const Place& first = first_places_[inst];
  const Place& place = places_[inst];
  if (first.row < 0 || place.row < 0) {
    return 0.0;
  }
  const odb::Point from = grid_.center(first.row, first.site, 0);
  const odb::Point to = grid_.center(place.row, place.site, 0);
  return std::abs(from.x() - to.x()) + std::abs(from.y() - to.y());
}

// Nets changed by a move, except those of new gates.
std::vector<int> TimingRepair::changedNets(int driver,
                                           const NetMove& move) const
{
  std::vector<int> nets{driver};
  if (move.kind == NetMove::kRemove) {
    const int inst = sizing_.driver_inst[driver];
    nets.push_back(nets_->driver(gateLoad(inst)));
    if (sizing_.inst_kind[inst] == GateKind::kInverter) {
      nets.push_back(nets_->driver(gateLoad(sizing_.driver_inst[nets.back()])));
    }
  }
  return nets;
}

bool TimingRepair::selectNet(int driver,
                             const NetMove& move,
                             const std::vector<int>& nets,
                             Batch& batch)
{
  for (const int net : nets) {
    const int inst = sizing_.driver_inst[net];
    if (changed_nets_[net] == selection_
        || (inst >= 0
            && (touched_[inst] == selection_ || chosen_[inst] == selection_))) {
      return false;
    }
    for (int i = 0; i < nets_->loadCount(net); i++) {
      const int to = sizing_.load_inst[nets_->load(net, i)];
      if (to >= 0 && chosen_[to] == selection_
          && std::ranges::none_of(nets, [&](int other) {
               return sizing_.driver_inst[other] == to;
             })) {
        return false;
      }
    }
  }
  if (!(move.kind == NetMove::kRemove ? removeGate(driver, batch)
                                      : insertGates(driver, move, batch))) {
    return false;
  }
  for (const int net : nets) {
    changed_nets_[net] = selection_;
    net_blocked_until_[net] = iteration_ + 1 + kMoveDelay;
    const int inst = sizing_.driver_inst[net];
    if (inst >= 0) {
      chosen_[inst] = selection_;
      touched_[inst] = selection_;
    }
    for (int i = 0; i < nets_->loadCount(net); i++) {
      const int to = sizing_.load_inst[nets_->load(net, i)];
      if (to >= 0) {
        touched_[to] = selection_;
      }
    }
  }
  return true;
}

int TimingRepair::takeSpare(GateKind kind)
{
  std::vector<int>& spares = spares_[kind == GateKind::kInverter];
  const int inst = spares.back();
  spares.pop_back();
  return inst;
}

bool TimingRepair::insertGates(int driver, const NetMove& move, Batch& batch)
{
  const GateChoice& choice = sizing_.gate_choices[first_choice_ + move.choice];
  const bool pair = choice.cells[1] >= 0;
  if (spares_[pair].size() < 2) {
    out_of_spares_ = true;
    return false;
  }
  std::vector<int> kept;
  std::vector<int> moved;
  const int end = move.kind == NetMove::kInsert
                      ? nets_->subtreeEnd(driver, move.target)
                      : 0;
  for (const int load : nets_->loads(driver)) {
    const int node = nets_->node(load);
    const bool moves = move.kind == NetMove::kInsert
                           ? node >= move.target && node < end
                           : (load_splits_[load] >> move.target & 1) != 0;
    (moves ? moved : kept).push_back(load);
  }
  if (moved.empty()) {
    return false;
  }

  const int width = sizing_.choice_width[first_choice_ + move.choice];
  int row = move.row;
  int site = move.site;
  const SiteView sites = grid_.view();
  if (row >= 0 && !sites.isFree(row, site, width)) {
    // An earlier move took the sites.
    const odb::Point center = grid_.center(row, site, width);
    const SiteView::Place place
        = sites.find(width, center.x(), center.y(), max_distance_ / 2);
    row = place.row;
    site = place.site;
  }
  if (row < 0 && fix_hold_ && shift_) {
    const int node = move.kind == NetMove::kInsert ? move.target : 0;
    const Place place
        = makeSpace(driver, width, nets_->nodeLocation(driver, node), batch);
    row = place.row;
    site = place.site;
  }
  if (row < 0) {
    return false;
  }

  const GateKind kind = pair ? GateKind::kInverter : GateKind::kBuffer;
  int from = driver;
  for (int i = 0; i < (pair ? 2 : 1); i++) {
    const int inst = takeSpare(kind);
    const int cell = choice.cells[i];
    const CellFamily& family = sizing_.families[sizing_.inst_family[inst]];
    const int gate_width = sizing_.cell_width[family.cell_begin + cell];
    const int load = gateLoad(inst);
    const int output = gateDriver(inst);
    grid_.mark(row, site, gate_width, true);
    batch.old_places.emplace_back(inst, Place{});
    setPlace(inst, {row, site, gate_width});
    // The spare gate still has its last cell.
    width_overflow_ += overflow(inst);
    nets_->setLocation(output, load, grid_.center(row, site, gate_width));
    site += gate_width;
    batch.new_gates.push_back(inst);
    for_hold_[inst] = fix_hold_;
    batch.moves.push_back({inst, cell});
    blocked_until_[inst] = iteration_ + 1 + kMoveDelay;
    net_blocked_until_[output] = iteration_ + 1 + kMoveDelay;
    kept.push_back(load);
    edits_.push_back({from, std::move(kept)});
    kept.clear();
    from = output;
    new_drivers_.push_back(output);
    source_drivers_.push_back(driver);
    batch.inserted++;
  }
  edits_.push_back({from, std::move(moved)});
  return true;
}

bool TimingRepair::removeGate(int driver, Batch& batch)
{
  const int inst = sizing_.driver_inst[driver];
  int pin = gateLoad(inst);
  int up = nets_->driver(pin);
  std::vector<int> removed{inst};
  if (sizing_.inst_kind[inst] == GateKind::kInverter) {
    const int first = sizing_.driver_inst[up];
    if (nets_->loadCount(up) == 1) {
      removed.push_back(first);
    } else {
      std::vector<int> kept = nets_->loads(up);
      std::erase(kept, pin);
      edits_.push_back({up, std::move(kept)});
    }
    pin = gateLoad(first);
    up = nets_->driver(pin);
  }
  std::vector<int> loads = nets_->loads(up);
  for (const int gate : removed) {
    const int load = gateLoad(gate);
    std::erase(loads, load);
    edits_.push_back({gateDriver(gate), {}});
    edits_.push_back({-1, {load}});
    batch.removed_gates.push_back(gate);
    batch.old_places.emplace_back(gate, places_[gate]);
    const Place& place = places_[gate];
    width_overflow_ -= overflow(gate);
    shift_distance_ -= shiftDistance(gate);
    if (place.row >= 0) {
      grid_.mark(place.row, place.site, place.width, false);
    }
    setPlace(gate, {});
    batch.removed++;
  }
  const std::vector<int> moved = nets_->loads(driver);
  loads.insert(loads.end(), moved.begin(), moved.end());
  edits_.push_back({up, std::move(loads)});
  return true;
}

bool TimingRepair::apply(Batch& batch)
{
  if (!edits_.empty()) {
    if (!nets_->connect(edits_)) {
      return false;
    }
    sizer_->edit(nets_->takePatch());
    const int scenes = graph_.num_scenes;
    std::vector<float> switch_power;
    std::vector<float> density;
    for (size_t i = 0; i < new_drivers_.size(); i++) {
      for (int scene = 0; scene < scenes; scene++) {
        const size_t from
            = static_cast<size_t>(source_drivers_[i]) * scenes + scene;
        const size_t to = static_cast<size_t>(new_drivers_[i]) * scenes + scene;
        sizing_.switch_power[to] = sizing_.switch_power[from];
        sizing_.driver_density[to] = sizing_.driver_density[from];
        switch_power.push_back(sizing_.switch_power[to]);
        density.push_back(sizing_.driver_density[to]);
      }
    }
    sizer_->setActivity(new_drivers_, switch_power, density);
  }
  for (const SizingMove& move : batch.moves) {
    if (move.choice >= 0) {
      batch.undo_moves.push_back({move.inst, cells_[move.inst]});
      width_overflow_ -= overflow(move.inst);
      cells_[move.inst] = move.choice;
      fitCell(move.inst, batch);
      width_overflow_ += overflow(move.inst);
    } else {
      batch.undo_moves.push_back(move);
      swapLoads(move);
    }
  }
  sizer_->applyMoves(batch.moves);
  sendPlaces();
  return true;
}

void TimingRepair::undo(const Batch& batch)
{
  nets_->undo(batch.net_state);
  sizer_->edit(nets_->takePatch());
  for (const SizingMove& move : batch.undo_moves) {
    if (move.choice >= 0) {
      cells_[move.inst] = move.choice;
    } else {
      swapLoads(move);
    }
  }
  sizer_->applyMoves(batch.undo_moves);
  // Free all sites first, since they can overlap the old ones.
  for (const auto& [inst, old_place] : batch.old_places) {
    const Place& place = places_[inst];
    if (place.row >= 0) {
      grid_.mark(place.row, place.site, place.width, false);
    }
  }
  for (auto it = batch.old_places.rbegin(); it != batch.old_places.rend();
       ++it) {
    const auto& [inst, place] = *it;
    if (place.row >= 0) {
      grid_.mark(place.row, place.site, place.width, true);
    }
    setPlace(inst, place);
  }
  width_overflow_ = batch.old_overflow;
  shift_distance_ = batch.old_shift;
  for (size_t i = 0; i < batch.shifted.size(); i++) {
    const odb::Point& shift = batch.shifts[i];
    movePins(batch.shifted[i], {-shift.x(), -shift.y()});
  }
  for (const int inst : batch.new_gates) {
    spares_[sizing_.inst_kind[inst] == GateKind::kInverter].push_back(inst);
  }
  sendPlaces();
}

void TimingRepair::accept(const std::vector<Batch>& batches)
{
  nets_->commit();
  for (const Batch& batch : batches) {
    for (const int inst : batch.removed_gates) {
      if (isSpare(inst)) {
        spares_[sizing_.inst_kind[inst] == GateKind::kInverter].push_back(inst);
      }
    }
  }
}

void TimingRepair::swapLoads(const SizingMove& move)
{
  const CellFamily& family = sizing_.families[sizing_.inst_family[move.inst]];
  const SwapPair& pair
      = sizing_.swap_pairs[family.pair_begin - move.choice - 1];
  int* loads = &loads_[sizing_.inst_load_begin[move.inst]];
  std::swap(loads[pair.input1], loads[pair.input2]);
}

void TimingRepair::setPlace(int inst, const Place& place)
{
  if (!site_insts_.empty()) {
    markSites(inst, false);
  }
  places_[inst] = place;
  changed_places_.push_back(inst);
  if (!site_insts_.empty()) {
    markSites(inst, true);
  }
}

// Use the free sites next to a cell that grew.
void TimingRepair::fitCell(int inst, Batch& batch)
{
  const CellFamily& family = sizing_.families[sizing_.inst_family[inst]];
  const int width = sizing_.cell_width[family.cell_begin + cells_[inst]];
  const Place place = places_[inst];
  const int extra = width - place.width;
  if (place.row >= 0 && extra > 0
      && grid_.view().isFree(place.row, place.site + place.width, extra)) {
    batch.old_places.emplace_back(inst, place);
    grid_.mark(place.row, place.site + place.width, extra, true);
    setPlace(inst, {place.row, place.site, width});
  }
}

// Sites the cell needs but does not have.
double TimingRepair::overflow(int inst) const
{
  if (places_[inst].row < 0) {
    return 0.0;
  }
  const CellFamily& family = sizing_.families[sizing_.inst_family[inst]];
  const float width = sizing_.cell_width[family.cell_begin + cells_[inst]];
  return std::max<double>(width - places_[inst].width, 0.0);
}

void TimingRepair::sendPlaces()
{
  PlacePatch patch;
  std::ranges::sort(changed_places_);
  changed_places_.erase(
      std::unique(changed_places_.begin(), changed_places_.end()),
      changed_places_.end());
  patch.insts = std::exchange(changed_places_, {});
  for (const int inst : patch.insts) {
    const Place& place = places_[inst];
    patch.rows.push_back(place.row);
    patch.sites.push_back(place.site);
    patch.widths.push_back(place.width);
  }
  patch.grid = grid_.takeChanges(patch.used);
  sizer_->place(patch);
}

int TimingRepair::gateLoad(int inst) const
{
  return loads_[sizing_.inst_load_begin[inst]];
}

int TimingRepair::gateDriver(int inst) const
{
  return sizing_.inst_drivers[sizing_.inst_driver_begin[inst]];
}

bool TimingRepair::isSpare(int inst) const
{
  return inst >= sizing_.num_insts - graph_.num_spares;
}

////////////////////////////////////////////////////////////////

void TimingRepair::writeNetlist()
{
  auto cell = [&](int inst) {
    const CellFamily& family = sizing_.families[sizing_.inst_family[inst]];
    return sizing_.cells[family.cell_begin + cells_[inst]];
  };
  // Removed gates have no net at their input.
  auto is_removed = [&](int inst) {
    return sizing_.inst_kind[inst] != GateKind::kOther && gateLoad(inst) >= 0
           && nets_->driver(gateLoad(inst)) < 0;
  };

  std::vector<odb::dbNet*> nets(graph_.num_drivers, nullptr);
  for (int i = 0; i < graph_.numNetlistDrivers(); i++) {
    nets[i] = network_->findFlatDbNet(graph_.driver_vertices[i]->pin());
  }
  const int first_spare = sizing_.num_insts - graph_.num_spares;
  for (int i = first_spare; i < sizing_.num_insts; i++) {
    if (is_removed(i)) {
      continue;
    }
    // Create upstream gates first.
    std::vector<int> chain;
    int driver = gateDriver(i);
    while (nets[driver] == nullptr) {
      chain.push_back(sizing_.driver_inst[driver]);
      driver = nets_->driver(gateLoad(chain.back()));
    }
    for (auto it = chain.rbegin(); it != chain.rend(); ++it) {
      const Place& place = places_[*it];
      const CellFamily& family = sizing_.families[sizing_.inst_family[*it]];
      const int width = sizing_.cell_width[family.cell_begin + cells_[*it]];
      editor_.setNamePrefix(mode_,
                            for_hold_[*it] ? Phase::kHold : Phase::kSetup);
      editor_.insertBuffer(nets[nets_->driver(gateLoad(*it))],
                           cell(*it),
                           grid_.center(place.row, place.site, width),
                           grid_.orient(place.row),
                           nets[gateDriver(*it)]);
      (for_hold_[*it] ? hold_inserted_ : inserted_)++;
    }
  }

  std::vector<std::pair<odb::dbITerm*, odb::dbNet*>> changes;
  auto connect = [&](int pin, int load) {
    const int driver = nets_->driver(load);
    if (pin == load && driver == graph_.load_driver[load]) {
      return;
    }
    odb::dbITerm* iterm = nullptr;
    odb::dbBTerm* bterm = nullptr;
    odb::dbModITerm* moditerm = nullptr;
    network_->staToDb(graph_.pin_vertices[pin]->pin(), iterm, bterm, moditerm);
    odb::dbNet* net = driver >= 0 ? nets[driver] : nullptr;
    if (iterm != nullptr && iterm->getNet() != net) {
      changes.emplace_back(iterm, net);
    }
  };
  for (int load = 0; load < graph_.numNetlistLoads(); load++) {
    if (sizing_.load_inst[load] < 0) {
      connect(load, load);
    }
  }
  std::vector<odb::dbInst*> removed;
  for (int inst = 0; inst < first_spare; inst++) {
    bool swapped = false;
    for (int i = sizing_.inst_load_begin[inst];
         i < sizing_.inst_load_begin[inst + 1];
         i++) {
      if (sizing_.inst_loads[i] >= 0) {
        connect(sizing_.inst_loads[i], loads_[i]);
        swapped |= sizing_.inst_loads[i] != loads_[i];
      }
    }
    swapped_ += swapped;
    if (is_removed(inst)) {
      removed.push_back(sizing_.insts[inst]);
      continue;
    }
    if (cells_[inst] != sizing_.inst_cell[inst]) {
      editor_.swapMaster(sizing_.insts[inst], cell(inst));
      resized_++;
    }
    const Place& place = places_[inst];
    if (place.row != first_places_[inst].row
        || place.site != first_places_[inst].site) {
      const SiteView sites = grid_.view();
      sizing_.insts[inst]->setLocationOrient(grid_.orient(place.row));
      sizing_.insts[inst]->setLocation(sites.x + place.site * sites.spacing,
                                       sites.row_y[place.row]);
      shifted_++;
    }
  }
  for (const auto& [iterm, net] : changes) {
    iterm->disconnect();
  }
  for (const auto& [iterm, net] : changes) {
    if (net != nullptr) {
      iterm->connect(net);
    }
  }
  for (odb::dbInst* inst : removed) {
    odb::dbNet* net = inst->getFirstOutput()->getNet();
    odb::dbInst::destroy(inst);
    odb::dbNet::destroy(net);
  }
  removed_ = removed.size();
}

////////////////////////////////////////////////////////////////

void TimingRepair::reportHeader() const
{
  std::string scenes;
  for (const sta::Scene* scene : sta_->scenes()) {
    scenes += (scenes.empty() ? "" : "/") + std::string(scene->name());
  }
  logger_->report("Values per scene are {}. Power in mW.", scenes);
  logger_->report(
      "{:>4} {:>6} {:>5} {:>6} {:>6} {:>5} {:>7} | {:>26} | {:>32} | {:>23} | "
      "{:>23} "
      "| {:>20}",
      "Iter",
      "Size",
      "Swap",
      "Insert",
      "Remove",
      "Move",
      "Gain",
      "WNS (ps)",
      "TNS (ns)",
      "Switching",
      "Dynamic",
      "Leakage");
}

void TimingRepair::report(const Batch* batch,
                          bool accepted,
                          const Metrics& metrics) const
{
  auto join = [&](double unit, int digits, auto&& value) {
    std::string text;
    for (const SceneMetrics& m : metrics) {
      text += (text.empty() ? "" : "/")
              + fmt::format("{:.{}f}", value(m) * unit, digits);
    }
    return text;
  };
  logger_->report(
      "{:>4} {:>6} {:>5} {:>6} {:>6} {:>5} {:>7.4f} | {:>26} | {:>32} | {:>23} "
      "| "
      "{:>23} | {:>20}{}",
      iteration_,
      batch ? batch->resized : 0,
      batch ? batch->swapped : 0,
      batch ? batch->inserted : 0,
      batch ? batch->removed : 0,
      batch ? batch->shifted.size() : 0,
      objective(metrics),
      join(1e12, 1, [](const SceneMetrics& m) { return m.setup_wns; }),
      join(1e9, 2, [](const SceneMetrics& m) { return m.setup_tns; }),
      join(1e3, 2, [](const SceneMetrics& m) { return m.switching; }),
      join(1e3, 2, [](const SceneMetrics& m) { return m.dynamic(); }),
      join(1e3, 4, [](const SceneMetrics& m) { return m.leakage; }),
      accepted ? "" : " undone");
}

}  // namespace opt
