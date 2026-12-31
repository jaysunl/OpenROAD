// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <functional>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "CellLibrary.h"
#include "TimingRepair.h"
#include "db_sta/dbSta.hh"
#include "odb/db.h"
#include "utl/Logger.h"

namespace opt {

namespace {

// Objective per second of hold TNS.
constexpr double kTnsWeight = 1e9;
// Setup TNS costs less than hold TNS. kSetupBudget is the real limit.
constexpr double kSetupCost = 0.1;
// Start with a high power cost so cheap gates are tried first.
constexpr double kFirstDelay = 1e-12;
// Cheap gates are much slower in the slow scenes, so limit the setup slack they
// use.
constexpr float kCheapSlackShare = 0.3f;
constexpr double kCheapSetupCost = 100.0;
constexpr double kPowerCostStep = 10.0;
// Setup TNS that hold fixing may lose in each scene. No WNS loss is allowed.
constexpr double kSetupBudget = 0.01;
constexpr double kNoise = 1e-14;

constexpr int kIterations = 40;
constexpr int kRecoveryIterations = 4;
// Stop when a round fixes less than this part of the remaining hold TNS.
constexpr double kMinProgress = 0.02;
constexpr int kMaxFailures = 2;
// Stop when all scenes are within these limits.
constexpr double kEnoughTns = 0.1e-9;
constexpr double kEnoughWns = 5e-12;
constexpr double kShrink = 0.5;
constexpr int kBudgetRetries = 5;
// Prefer moves right before endpoints. Elsewhere a side input can hide the
// delay.
constexpr float kInnerGain = 0.8f;
constexpr int kMaxPathNets = 5000;
// Sites next to registers are often taken, and a longer wire only adds delay.
constexpr double kMaxGateMoveUm = 15.0;
// Cells that can slide to make space for a new gate, and how far.
constexpr int kMaxSlides = 3;
constexpr int kMaxSlideSites = 5;

}  // namespace

void TimingRepair::fixHold()
{
  const auto start = std::chrono::steady_clock::now();
  fix_hold_ = true;
  hold_start_ = metrics_;
  max_distance_ = kMaxGateMoveUm * block_->getDbUnitsPerMicron();
  sizer_->fixHold(kHoldMargin, max_distance_);
  std::ranges::fill(blocked_until_, 0);
  std::ranges::fill(net_blocked_until_, 0);
  fixed_paths_.assign(graph_.num_drivers, 0);
  hold_ends_.assign(slacks_.size(), 0);
  site_insts_.assign(grid_.used().size(), -1);
  for (int inst = 0; inst < sizing_.num_insts; inst++) {
    markSites(inst, true);
  }
  findHoldEnds();
  iteration_ = 0;
  reportHold(nullptr, true);
  // Try cheap gates first. Paths that are also setup critical need faster ones.
  const int setup_choices = sizing_.num_setup_choices;
  setGateChoices(setup_choices, sizing_.gate_choices.size() - setup_choices);
  sizer_->setSlackShare(kCheapSlackShare);
  setup_guard_ = kCheapSetupCost;
  addHoldDelay();
  sizer_->setSlackShare(1.0f);
  setup_guard_ = 1.0;
  setGateChoices(0, setup_choices);
  addHoldDelay();
  sizer_->setSlackShare(kSlackShare);
  recoverHoldPower();
  site_insts_.clear();
  hold_time_
      = std::chrono::duration<double>(std::chrono::steady_clock::now() - start)
            .count();
}

void TimingRepair::setGateChoices(int first, int count)
{
  first_choice_ = first;
  num_choices_ = count;
  sizer_->setGateChoices(first, count);
  std::ranges::fill(blocked_until_, 0);
  std::ranges::fill(net_blocked_until_, 0);
}

// Lower the power cost when progress is slow, and stop once it is at 1.
void TimingRepair::addHoldDelay()
{
  double fraction = 1.0;
  int failures = 0;
  double power_cost = firstPowerCost();
  setHoldWeights(power_cost);
  double need = holdNeed();
  while (iteration_ < kIterations && failures < kMaxFailures && !isHoldMet()) {
    if (nets_->isAlmostFull()) {
      nets_->commit();
    }
    sizer_->findGradients(holdWeights());
    net_slacks_ = sizer_->netSlacks();
    findHoldNets();
    const std::vector<Candidate> candidates = findHoldCandidates();
    if (!isWorthwhile(candidates, need)) {
      if (power_cost == 1.0) {
        break;
      }
      power_cost = std::max(power_cost / kPowerCostStep, 1.0);
      setHoldWeights(power_cost);
      continue;
    }
    Batch batch
        = selectMoves(candidates, std::ceil(fraction * candidates.size()));
    const bool empty = batch.picks.empty();
    const double old_need = need;
    if (!empty && tryHoldBatch(batch)) {
      need = holdNeed();
      if (need > (1.0 - kMinProgress) * old_need) {
        failures = 0;
        continue;
      }
    }
    if (power_cost > 1.0) {
      power_cost = std::max(power_cost / kPowerCostStep, 1.0);
      setHoldWeights(power_cost);
      std::ranges::fill(blocked_until_, 0);
      std::ranges::fill(net_blocked_until_, 0);
    } else if (empty) {
      break;
    } else {
      failures++;
      fraction *= kShrink;
    }
  }
}

// Check if the moves can make enough progress when all of them work.
bool TimingRepair::isWorthwhile(const std::vector<Candidate>& candidates,
                                double need) const
{
  double gain = 0.0;
  for (const Candidate& candidate : candidates) {
    gain += candidate.gain;
  }
  return gain > -kMinProgress * need * tnsWeight(0);
}

// Downsize or remove hold gates that are no longer needed.
void TimingRepair::recoverHoldPower()
{
  setHoldWeights(1.0);
  std::ranges::fill(blocked_until_, 0);
  std::ranges::fill(net_blocked_until_, 0);
  for (int i = 0; i < kRecoveryIterations; i++) {
    if (nets_->isAlmostFull()) {
      nets_->commit();
    }
    sizer_->findGradients(holdWeights());
    net_slacks_ = sizer_->netSlacks();
    findHoldNets();
    const std::vector<Candidate> candidates = findRecoveryCandidates();
    Batch batch = selectMoves(candidates, candidates.size());
    if (batch.picks.empty() || !tryHoldBatch(batch)) {
      break;
    }
  }
}

bool TimingRepair::tryHoldBatch(Batch& batch)
{
  iteration_++;
  const bool better = applyWithinBudget(batch);
  reportHold(&batch, better);
  if (better) {
    std::vector<Batch> batches;
    batches.push_back(std::move(batch));
    accept(batches);
    findHoldEnds();
    // A path can need more delay than one gate has.
    std::ranges::fill(blocked_until_, 0);
    std::ranges::fill(net_blocked_until_, 0);
  } else {
    undo(batch);
    metrics_ = measure();
  }
  return better;
}

// Only endpoints that had a violation get the hold margin.
void TimingRepair::findHoldEnds()
{
  for (size_t i = 0; i < slacks_.size(); i++) {
    if (!TimingGraph::isMax(i % graph_.num_aps) && slacks_[i] < 0.0f) {
      hold_ends_[i] = 1;
    }
  }
  hold_value_ = holdValue();
}

double TimingRepair::holdNeed() const
{
  double need = 0.0;
  for (int scene = 0; scene < graph_.num_scenes; scene++) {
    need += holdNeed(scene);
  }
  return need;
}

double TimingRepair::holdNeed(int scene) const
{
  double need = 0.0;
  for (size_t i = 2 * scene; i < slacks_.size(); i += graph_.num_aps) {
    need += std::min(slacks_[i] - (hold_ends_[i] ? kHoldMargin : 0.0f), 0.0f);
  }
  return need;
}

bool TimingRepair::isHoldMet() const
{
  return std::ranges::all_of(metrics_, [](const SceneMetrics& m) {
    return m.hold_tns >= -kEnoughTns && m.hold_wns >= -kEnoughWns;
  });
}

// Power cost at which the leakage of the cheapest gate is worth kFirstDelay.
double TimingRepair::firstPowerCost() const
{
  double cheapest = CellLibrary::kInf;
  const int spare = sizing_.num_insts - graph_.num_spares;
  for (int i = first_choice_; i < first_choice_ + num_choices_; i++) {
    const GateChoice& choice = sizing_.gate_choices[i];
    const bool pair = choice.cells[1] >= 0;
    const CellFamily& family
        = sizing_
              .families[sizing_.inst_family
                            [spare + (pair ? sizing_.num_spare_buffers : 0)]];
    double cost = 0.0;
    for (int j = 0; j < (pair ? 2 : 1); j++) {
      const size_t cell = family.cell_begin + choice.cells[j];
      for (int scene = 0; scene < graph_.num_scenes; scene++) {
        cost += weights_.leakage[scene]
                * sizing_.cell_leakage[cell * graph_.num_scenes + scene];
      }
    }
    cheapest = std::min(cheapest, cost);
  }
  return cheapest > 0.0 ? std::max(kFirstDelay * tnsWeight(0) / cheapest, 1.0)
                        : 1.0;
}

void TimingRepair::setHoldWeights(double power_cost)
{
  SizerWeights weights = weights_;
  for (int ap = 0; ap < graph_.num_aps; ap++) {
    weights.guard[ap]
        = tnsWeight(ap) * (TimingGraph::isMax(ap) ? setup_guard_ : 1.0);
  }
  for (auto* power :
       {&weights.switching, &weights.internal, &weights.leakage}) {
    for (float& weight : *power) {
      weight *= power_cost;
    }
  }
  sizer_->setWeights(weights);
}

double TimingRepair::tnsWeight(int ap) const
{
  return (TimingGraph::isMax(ap) ? kSetupCost : 1.0) * kTnsWeight
         / metrics_.size();
}

double TimingRepair::holdValue() const
{
  auto ratio = [](double value, double start) {
    return start != 0.0 ? value / std::abs(start) : 0.0;
  };
  double sum = 0.0;
  for (size_t i = 0; i < metrics_.size(); i++) {
    const SceneMetrics& m = metrics_[i];
    const SceneMetrics& s = start_[i];
    sum += kTnsWeight * (holdNeed(i) + kSetupCost * m.setup_tns)
           - kPowerWeight
                 * (ratio(m.dynamic(), s.dynamic())
                    + ratio(m.leakage, s.leakage));
  }
  return sum / metrics_.size() - weights_.width * width_overflow_
         - weights_.shift * shift_distance_;
}

std::vector<float> TimingRepair::holdWeights() const
{
  std::vector<float> weights(slacks_.size(), 0.0f);
  for (size_t i = 0; i < slacks_.size(); i++) {
    const float target = hold_ends_[i] ? kHoldMargin : 0.0f;
    if (slacks_[i] < target) {
      weights[i] = tnsWeight(i % graph_.num_aps);
    }
  }
  return weights;
}

// Find moves on paths that need delay. Removals are left to recoverHoldPower.
std::vector<TimingRepair::Candidate> TimingRepair::findHoldCandidates()
{
  std::vector<Candidate> candidates = findCandidates();
  std::erase_if(candidates, [&](Candidate& candidate) {
    if (candidate.kind == Candidate::kNet
        && net_moves_[candidate.id].kind == NetMove::kRemove) {
      return true;
    }
    const std::vector<int> nets = drivenNets(candidate);
    if (std::ranges::none_of(nets,
                             [&](int net) { return needs_delay_[net]; })) {
      return true;
    }
    bool ends = false;
    for (const int net : nets) {
      for (int i = 0; i < nets_->loadCount(net); i++) {
        ends |= sizing_.load_inst[nets_->load(net, i)] < 0;
      }
    }
    if (!ends) {
      candidate.gain *= kInnerGain;
    }
    return false;
  });
  std::ranges::sort(candidates, [](const Candidate& a, const Candidate& b) {
    return std::tuple(-a.gain, a.kind, a.id)
           < std::tuple(-b.gain, b.kind, b.id);
  });
  return candidates;
}

std::vector<TimingRepair::Candidate> TimingRepair::findRecoveryCandidates()
{
  std::vector<Candidate> candidates = findCandidates();
  std::erase_if(candidates, [&](const Candidate& candidate) {
    if (candidate.kind == Candidate::kNet) {
      return net_moves_[candidate.id].kind != NetMove::kRemove
             || !for_hold_[sizing_.driver_inst[candidate.id]];
    }
    return !for_hold_[candidate.id];
  });
  return candidates;
}

// Apply the moves that keep the DRV limits and the setup budget. Return false
// if hold does not improve.
bool TimingRepair::applyWithinBudget(Batch& batch)
{
  const std::vector<float> old_violations = violations_;
  const std::vector<float> old_slacks = net_slacks_;
  bool dropped_all = false;
  for (int i = 0;; i++) {
    applyLegal(batch);
    if (batch.picks.empty()) {
      return false;
    }
    const bool legal = isWithinBudget();
    if (legal && holdValue() > hold_value_) {
      return true;
    }
    if (i == kBudgetRetries || (legal && dropped_all)) {
      return false;
    }
    // Moves that only trade setup for hold can hide the good ones.
    dropped_all = legal;
    std::vector<Candidate> kept = dropSetupLosses(batch, old_slacks, legal);
    if (legal && kept.size() == batch.picks.size()) {
      return false;
    }
    undo(batch);
    violations_ = old_violations;
    net_slacks_ = old_slacks;
    batch = selectMoves(kept, kept.size());
  }
}

bool TimingRepair::isWithinBudget() const
{
  for (size_t i = 0; i < metrics_.size(); i++) {
    const SceneMetrics& m = metrics_[i];
    const SceneMetrics& s = hold_start_[i];
    if (m.setup_wns < s.setup_wns - kNoise
        || m.setup_tns < (1.0 + kSetupBudget) * s.setup_tns - kNoise) {
      return false;
    }
  }
  return true;
}

// Drop moves that break the setup WNS. If there are none, drop the half with
// the most setup loss per gain. drop_all drops all moves with setup loss.
std::vector<TimingRepair::Candidate> TimingRepair::dropSetupLosses(
    const Batch& batch,
    const std::vector<float>& old_slacks,
    bool drop_all)
{
  sizer_->findGradients(holdWeights());
  const std::vector<float> slacks = sizer_->netSlacks();
  const std::vector<int> old_net = oldNets();
  std::vector<Candidate> kept;
  std::vector<std::pair<float, Candidate>> losses;
  for (const Pick& pick : batch.picks) {
    bool breaks_wns = false;
    float loss = 0.0f;
    for (const int net : pick.nets) {
      for (int ap = 0; ap < graph_.num_aps; ap++) {
        if (!TimingGraph::isMax(ap)) {
          continue;
        }
        const float slack
            = slacks[static_cast<size_t>(net) * graph_.num_aps + ap];
        const float old_slack
            = old_slacks[static_cast<size_t>(old_net[net]) * graph_.num_aps
                         + ap];
        const float drop = std::min(old_slack, 0.0f) - slack;
        if (slack < 0.0f && drop > kNoise) {
          loss = std::max(loss, drop);
          breaks_wns
              |= slack < hold_start_[TimingGraph::scene(ap)].setup_wns - kNoise;
        }
      }
    }
    if (loss == 0.0f) {
      kept.push_back(pick.candidate);
    } else if (!breaks_wns) {
      losses.emplace_back(loss / pick.candidate.gain, pick.candidate);
    }
  }
  if (drop_all) {
    return kept;
  }
  if (losses.size() + kept.size() == batch.picks.size()) {
    std::ranges::stable_sort(losses, {}, &std::pair<float, Candidate>::first);
    if (losses.empty()) {
      kept.resize(kept.size() / 2);
    }
    losses.resize(losses.size() / 2);
  }
  for (const auto& [loss, candidate] : losses) {
    kept.push_back(candidate);
  }
  std::ranges::stable_sort(kept, std::greater{}, &Candidate::gain);
  return kept;
}

////////////////////////////////////////////////////////////////

std::vector<int> TimingRepair::drivenNets(const Candidate& candidate) const
{
  if (candidate.kind == Candidate::kNet) {
    return {candidate.id};
  }
  std::vector<int> nets;
  for (int i = sizing_.inst_driver_begin[candidate.id];
       i < sizing_.inst_driver_begin[candidate.id + 1];
       i++) {
    if (sizing_.inst_drivers[i] >= 0) {
      nets.push_back(sizing_.inst_drivers[i]);
    }
  }
  return nets;
}

std::vector<int> TimingRepair::inputNets(int driver) const
{
  std::vector<int> nets;
  const int inst = sizing_.driver_inst[driver];
  if (inst >= 0) {
    for (int i = sizing_.inst_load_begin[inst];
         i < sizing_.inst_load_begin[inst + 1];
         i++) {
      if (loads_[i] >= 0 && nets_->driver(loads_[i]) >= 0) {
        nets.push_back(nets_->driver(loads_[i]));
      }
    }
  }
  return nets;
}

// Find the nets on violating paths to the hold endpoints.
void TimingRepair::findHoldNets()
{
  needs_delay_.assign(graph_.num_drivers, 0);
  std::vector<int> nets;
  auto add = [&](int net) {
    if (needs_delay_[net]) {
      return;
    }
    for (int ap = 0; ap < graph_.num_aps; ap++) {
      if (!TimingGraph::isMax(ap)
          && net_slacks_[static_cast<size_t>(net) * graph_.num_aps + ap]
                 < 0.0f) {
        needs_delay_[net] = 1;
        nets.push_back(net);
        return;
      }
    }
  };
  for (size_t i = 0; i < slacks_.size(); i++) {
    if (hold_ends_[i] && slacks_[i] < kHoldMargin) {
      const int end = i / graph_.num_aps;
      for (int j = graph_.end_begin[end]; j < graph_.end_begin[end + 1]; j++) {
        const int pin = graph_.ends[j].pin;
        if (pin < graph_.num_loads && nets_->driver(pin) >= 0) {
          add(nets_->driver(pin));
        }
      }
    }
  }
  for (size_t i = 0; i < nets.size(); i++) {
    for (const int net : inputNets(nets[i])) {
      add(net);
    }
  }
}

// Moves are scored independently, so two on one path would add delay twice.
bool TimingRepair::isOnFixedPath(const Candidate& candidate) const
{
  return std::ranges::any_of(drivenNets(candidate), [&](int net) {
    return fixed_paths_[net] == selection_;
  });
}

// Mark the nets before and after a move that need delay.
void TimingRepair::markFixedPaths(const Candidate& candidate)
{
  const std::vector<int> first = drivenNets(candidate);
  for (const bool forward : {true, false}) {
    std::vector<int> nets = first;
    for (size_t i = 0; i < nets.size() && i < kMaxPathNets; i++) {
      auto add = [&](int net) {
        if (fixed_paths_[net] != selection_ && needs_delay_[net]) {
          fixed_paths_[net] = selection_;
          nets.push_back(net);
        }
      };
      if (forward) {
        for (int j = 0; j < nets_->loadCount(nets[i]); j++) {
          const int inst = sizing_.load_inst[nets_->load(nets[i], j)];
          if (inst >= 0) {
            for (const int net : drivenNets({0.0f, Candidate::kCell, inst})) {
              add(net);
            }
          }
        }
      } else {
        for (const int net : inputNets(nets[i])) {
          add(net);
        }
      }
    }
  }
  for (const int net : first) {
    fixed_paths_[net] = selection_;
  }
}

TimingRepair::Place TimingRepair::makeSpace(int driver,
                                            int width,
                                            const odb::Point& center,
                                            Batch& batch)
{
  const SiteView sites = grid_.view();
  const int first_row = sites.findRow(center.y());
  const int target
      = (center.x() - width * sites.spacing / 2 - sites.x) / sites.spacing;
  int best = max_distance_ + 1;
  Place place;
  std::vector<std::pair<int, CellShift>> slides;
  for (int step = 0; step < 2 * sites.num_rows; step++) {
    if (step > 1 && (step / 2 - 1) * sites.height > best) {
      break;
    }
    const int row = first_row + (step & 1 ? (step + 1) / 2 : -(step / 2));
    if (row < 0 || row >= sites.num_rows) {
      continue;
    }
    const int dy = std::abs(sites.row_y[row] + sites.height / 2 - center.y());
    if (dy >= best) {
      continue;
    }
    const int reach = (best - dy) / sites.spacing + 1;
    const int last = std::min(target + width + reach, sites.num_sites);
    for (int i = std::max(target - reach, 0); i < last; i++) {
      if (!sites.isFree(row, i, 1)) {
        continue;
      }
      int begin = i;
      while (sites.isFree(row, begin - 1, 1)) {
        begin--;
      }
      while (sites.isFree(row, i, 1)) {
        i++;
      }
      const int need = std::max(width - (i - begin), 0);
      for (const int side : {1, -1}) {
        // Cells on this side slide, so the gate goes to the other side.
        const int site = need == 0 ? std::clamp(target, begin, i - width)
                                   : (side > 0 ? begin : i - width);
        const int distance = dy + std::abs(site - target) * sites.spacing;
        if (distance >= best
            || !findSlides(row, side > 0 ? i : begin, side, need)) {
          continue;
        }
        int cost = distance;
        for (const auto& [inst, shift] : slides_) {
          cost += std::abs(shift.site - places_[inst].site) * sites.spacing;
        }
        if (cost < best && canSlide(driver)) {
          best = cost;
          place = {row, site, width};
          slides = slides_;
        }
      }
    }
  }
  // Move the farthest cell first.
  for (auto it = slides.rbegin(); it != slides.rend(); ++it) {
    if (!shiftCell(it->first, it->second, batch)) {
      return {};
    }
  }
  return place;
}

bool TimingRepair::findSlides(int row, int edge, int side, int need)
{
  const SiteView sites = grid_.view();
  auto next = [&] { return side > 0 ? edge : edge - 1; };
  slides_.clear();
  while (need > 0) {
    if (static_cast<int>(slides_.size()) == kMaxSlides || need > kMaxSlideSites
        || next() < 0 || next() >= sites.num_sites) {
      return false;
    }
    const int inst
        = site_insts_[static_cast<size_t>(row) * sites.num_sites + next()];
    if (inst < 0 || overflow(inst) > 0.0) {
      return false;
    }
    const Place& place = places_[inst];
    slides_.emplace_back(inst, CellShift{0.0f, row, place.site + side * need});
    edge = side > 0 ? place.site + place.width : place.site;
    for (; need > 0 && sites.isFree(row, next(), 1); edge += side) {
      need--;
    }
  }
  return true;
}

// Moves in a batch must not share nets.
bool TimingRepair::canSlide(int driver) const
{
  std::vector<int> nets{driver};
  for (const auto& [inst, shift] : slides_) {
    if (touched_[inst] == selection_ || chosen_[inst] == selection_) {
      return false;
    }
    const size_t count = nets.size();
    for (const int net : instNets(inst)) {
      if (net < 0 || !sizing_.net_complete[net] || nets_->loadCount(net) == 0
          || changed_nets_[net] == selection_
          || std::find(nets.begin(), nets.begin() + count, net)
                 != nets.begin() + count) {
        return false;
      }
      nets.push_back(net);
    }
  }
  return true;
}

void TimingRepair::markSites(int inst, bool used)
{
  const Place& place = places_[inst];
  if (place.row < 0) {
    return;
  }
  const size_t first
      = static_cast<size_t>(place.row) * grid_.view().num_sites + place.site;
  for (size_t i = first; i < first + place.width; i++) {
    if (used) {
      site_insts_[i] = inst;
    } else if (site_insts_[i] == inst) {
      site_insts_[i] = -1;
    }
  }
}

void TimingRepair::reportHold(const Batch* batch, bool accepted) const
{
  auto join = [&](double unit, int digits, auto&& value) {
    std::string text;
    for (const SceneMetrics& m : metrics_) {
      text += (text.empty() ? "" : "/")
              + fmt::format("{:.{}f}", value(m) * unit, digits);
    }
    return text;
  };
  constexpr const char* kFormat
      = "{:>4} {:>6} {:>5} {:>6} {:>6} | {:>17} | {:>23} | {:>20} | {:>26} | "
        "{:>32} | {:>23} | {:>20}{}";
  if (batch == nullptr) {
    logger_->report(kFormat,
                    "Iter",
                    "Size",
                    "Swap",
                    "Insert",
                    "Remove",
                    "Hold WNS (ps)",
                    "Hold TNS (ns)",
                    "Hold ends",
                    "Setup WNS (ps)",
                    "Setup TNS (ns)",
                    "Dynamic",
                    "Leakage",
                    "");
  }
  logger_->report(
      kFormat,
      iteration_,
      batch ? batch->resized : 0,
      batch ? batch->swapped : 0,
      batch ? batch->inserted : 0,
      batch ? batch->removed : 0,
      join(1e12, 1, [](const SceneMetrics& m) { return m.hold_wns; }),
      join(1e9, 3, [](const SceneMetrics& m) { return m.hold_tns; }),
      join(1.0,
           0,
           [](const SceneMetrics& m) {
             return static_cast<double>(m.hold_ends);
           }),
      join(1e12, 1, [](const SceneMetrics& m) { return m.setup_wns; }),
      join(1e9, 2, [](const SceneMetrics& m) { return m.setup_tns; }),
      join(1e3, 2, [](const SceneMetrics& m) { return m.dynamic(); }),
      join(1e3, 4, [](const SceneMetrics& m) { return m.leakage; }),
      accepted ? "" : " undone");
}

}  // namespace opt
