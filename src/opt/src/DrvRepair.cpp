// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include "DrvRepair.h"

#include <algorithm>
#include <cmath>
#include <map>
#include <memory>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include "CellLibrary.h"
#include "db_sta/dbNetwork.hh"
#include "db_sta/dbSta.hh"
#include "dpl/Opendp.h"
#include "est/EstimateParasitics.h"
#include "odb/db.h"
#include "odb/dbTypes.h"
#include "sta/Delay.hh"
#include "sta/Graph.hh"
#include "sta/Liberty.hh"
#include "sta/MinMax.hh"
#include "sta/Mode.hh"
#include "sta/Network.hh"
#include "sta/PortDirection.hh"
#include "sta/Scene.hh"
#include "sta/Transition.hh"
#include "utl/Logger.h"

namespace opt {

namespace {
constexpr float kInf = CellLibrary::kInf;

bool noWorse(float before, float after)
{
  return before >= 0.0f ? after >= 0.0f : after >= before - 1e-4f;
}

bool noWorse(const DrvStatus& before, const DrvStatus& after)
{
  for (size_t si = 0; si < after.scene_slack.size(); si++) {
    if (!noWorse(before.scene_slack[si], after.scene_slack[si])) {
      return false;
    }
  }
  return noWorse(before.fanout_slack, after.fanout_slack);
}

bool slackWorse(float before, float after)
{
  return after < 0.0f && after < before - DrvRepair::kSlackTolerance;
}
}  // namespace

DrvRepair::DrvRepair(odb::dbDatabase* db,
                     sta::dbSta* sta,
                     est::EstimateParasitics* est,
                     dpl::Opendp* opendp,
                     utl::Logger* logger,
                     CellLibrary& lib)
    : db_(db),
      sta_(sta),
      db_network_(sta->getDbNetwork()),
      network_(sta->network()),
      est_(est),
      opendp_(opendp),
      logger_(logger),
      lib_(lib),
      checker_(sta),
      tree_(sta, est, lib),
      editor_(sta->getDbNetwork())
{
}

void DrvRepair::run(const std::string& mode, int max_passes, bool verbose)
{
  block_ = db_->getChip()->getBlock();
  editor_.setBlock(block_);
  editor_.setNamePrefix(mode, Phase::kDrv);
  upsized_ = buffered_nets_ = inserted_buffers_ = downsized_ = 0;
  timing_stale_ = false;
  failures_.clear();
  min_buffer_area_ = kInf;

  if (est_->getParasiticsSrc() == est::ParasiticsSrc::kNone) {
    est_->estimateParasitics(est::ParasiticsSrc::kPlacement);
  }
  lib_.init();
  checker_.init();
  for (const sta::LibertyCell* buf : lib_.buffers()) {
    min_buffer_area_ = std::min(min_buffer_area_, buf->area());
  }
  est::IncrementalParasiticsGuard guard(est_);

  const int passes = max_passes > 0 ? max_passes : kDefaultPasses;
  std::vector<const sta::Pin*> drvrs;
  for (int pass = 1; pass <= passes; pass++) {
    drvrs = collect();
    logger_->info(utl::OPT,
                  13,
                  "Pass {}: {} drivers with DRV violations (10% margin).",
                  pass,
                  drvrs.size());
    if (drvrs.empty()) {
      break;
    }
    failures_.clear();
    repairNets(drvrs);
    ensureTimingValid();
    guard.update();
  }

  ensureTimingValid();
  legalize();
  guard.update();
  sta_->findDelays();

  std::erase_if(drvrs, [this](const sta::Pin* drvr) {
    return !checker_.check(drvr).needsRepair();
  });
  unfixed_ = {drvrs.begin(), drvrs.end()};
  logger_->info(utl::OPT,
                14,
                "Inserted {} buffers on {} nets.",
                inserted_buffers_,
                buffered_nets_);
  logger_->info(utl::OPT, 15, "Upsized {} cells.", upsized_);
  logger_->info(utl::OPT, 16, "Downsized {} cells.", downsized_);
  if (verbose) {
    reportSummary(drvrs);
  } else {
    logger_->info(utl::OPT, 17, "Could not fix {} nets.", drvrs.size());
  }
}

void DrvRepair::fixNewViolations()
{
  est::IncrementalParasiticsGuard guard(est_);
  std::vector<const sta::Pin*> drvrs = collect();
  std::erase_if(drvrs, [this](const sta::Pin* drvr) {
    return unfixed_.contains(drvr) || !checker_.check(drvr).isViolated();
  });
  if (drvrs.empty()) {
    return;
  }
  repairNets(drvrs);
  ensureTimingValid();
  legalize();
  guard.update();
  sta_->findDelays();
  const int left = std::ranges::count_if(drvrs, [this](const sta::Pin* drvr) {
    return checker_.check(drvr).isViolated();
  });
  logger_->info(utl::OPT,
                34,
                "Fixed {} of {} nets with new DRV violations.",
                drvrs.size() - left,
                drvrs.size());
}

void DrvRepair::reportSummary(const std::vector<const sta::Pin*>& drvrs) const
{
  logger_->info(utl::OPT, 18, "DRV fixing summary");
  if (!drvrs.empty()) {
    logger_->info(utl::OPT, 19, "Reasons for remaining DRV violations:");
  }
  logger_->info(utl::OPT,
                20,
                "Total {} net(s) have violations which can't be fixed by DRV "
                "optimization.",
                drvrs.size());

  auto reportReasons = [&](const char* title, const char* Failure::*reason) {
    std::map<std::string, int> counts;
    for (const sta::Pin* drvr : drvrs) {
      auto it = failures_.find(drvr);
      const char* why = it == failures_.end() ? nullptr : it->second.*reason;
      counts[why ? why : "a later change caused the violation"]++;
    }
    std::vector<std::pair<std::string, int>> sorted(counts.begin(),
                                                    counts.end());
    std::ranges::stable_sort(sorted, [](const auto& a, const auto& b) {
      return a.second > b.second;
    });
    logger_->info(utl::OPT, 21, "{} failure reasons", title);
    for (const auto& [why, count] : sorted) {
      logger_->info(utl::OPT,
                    22,
                    "    {} net(s): Could not be fixed because {}.",
                    count,
                    why);
    }
  };
  if (!drvrs.empty()) {
    reportReasons("Buffering", &Failure::buffer);
    reportReasons("Resizing", &Failure::resize);
  }
}

std::vector<const sta::Pin*> DrvRepair::collect()
{
  // Repair from inputs to outputs so slews are fixed upstream first.
  std::vector<const sta::Pin*> drvrs;
  sta_->findDelays();
  for (sta::Vertex* vertex : sta_->levelizedDrvrVertices()) {
    const sta::Pin* pin = vertex->pin();
    if (!skip(pin) && checker_.check(pin).needsRepair()) {
      drvrs.push_back(pin);
    }
  }
  return drvrs;
}

bool DrvRepair::skip(const sta::Pin* drvr) const
{
  const sta::Net* net = network_->net(drvr);
  if (net == nullptr) {
    return true;
  }
  for (sta::Mode* mode : sta_->modes()) {
    if (sta_->isClock(drvr, mode)) {
      return true;
    }
  }
  odb::dbNet* db_net = db_network_->staToDb(net);
  if (db_net == nullptr || db_net->isSpecial() || db_net->isDoNotTouch()) {
    return true;
  }
  const odb::dbSigType type = db_net->getSigType();
  if (type == odb::dbSigType::POWER || type == odb::dbSigType::GROUND
      || type == odb::dbSigType::CLOCK) {
    return true;
  }
  odb::dbITerm* iterm = nullptr;
  odb::dbBTerm* bterm = nullptr;
  odb::dbModITerm* moditerm = nullptr;
  db_network_->staToDb(drvr, iterm, bterm, moditerm);
  if (iterm && iterm->getInst()->isDoNotTouch()) {
    return true;
  }
  if (!network_->isTopLevelPort(drvr)) {
    const sta::LibertyCell* cell
        = network_->libertyCell(network_->instance(drvr));
    if (cell == nullptr || cell->isClockGate()) {
      return true;
    }
  }
  return false;
}

const char* DrvRepair::resizeBlocked(const sta::Pin* drvr) const
{
  if (network_->isTopLevelPort(drvr)) {
    return "the driver is an input port";
  }
  odb::dbInst* inst = db_network_->staToDb(network_->instance(drvr));
  const sta::LibertyCell* cell
      = network_->libertyCell(network_->instance(drvr));
  if (inst == nullptr || cell == nullptr || cell->isMacro()) {
    return "the driver is a macro";
  }
  // Registers are clock sinks and cannot be resized.
  if (cell->isSequential()) {
    return "the driver is a register";
  }
  if (inst->isFixed()) {
    return "the driver is fixed";
  }
  if (lib_.equivCells(cell).size() <= 1) {
    return "the driver has no equivalent cells";
  }
  return nullptr;
}

const char* DrvRepair::bufferBlocked(const sta::Pin* drvr) const
{
  const sta::Net* net = network_->net(drvr);
  std::unique_ptr<sta::NetPinIterator> it(network_->pinIterator(net));
  int loads = 0;
  while (it->hasNext()) {
    const sta::Pin* pin = it->next();
    if (pin == drvr) {
      continue;
    }
    if (network_->isTopLevelPort(pin)) {
      return "the net drives an output port";  // TODO: buffer output port nets
    }
    loads++;
  }
  if (loads == 0) {
    return "the net has no loads";
  }
  return loads > BufferTree::kMaxLoads ? "the net has too many loads" : nullptr;
}

void DrvRepair::repairNets(const std::vector<const sta::Pin*>& drvrs)
{
  std::vector<Job> jobs;
  jobs.reserve(drvrs.size());
  for (const sta::Pin* drvr : drvrs) {
    const char* resize_blocked = resizeBlocked(drvr);
    const char* buffer_blocked = bufferBlocked(drvr);
    failures_[drvr]
        = {buffer_blocked ? buffer_blocked : "no buffer tree meets the limits",
           resize_blocked ? resize_blocked : "there is no stronger cell"};
    Job job;
    job.drvr = drvr;
    job.can_resize = resize_blocked == nullptr;
    job.can_buffer = buffer_blocked == nullptr;
    jobs.push_back(std::move(job));
  }

  // Each round fixes nets that do not touch each other.
  std::unordered_map<const sta::Pin*, NetRoom> rooms;
  while (!jobs.empty()) {
    ensureTimingValid();
    const std::vector<Job*> picks = pickJobs(jobs, rooms);
    for (Job* job : picks) {
      apply(*job);
    }
    if (!picks.empty()) {
      update();
    }
    for (Job* job : picks) {
      job->accepted = accept(*job);
    }
    for (Job* job : picks) {
      if (job->accepted) {
        for (size_t i = 1; i < job->affected.size(); i++) {
          if (auto it = rooms.find(job->affected[i]); it != rooms.end()) {
            it->second.uses(job->added_cap[i]);
          }
        }
        finish(*job);
      } else {
        undo(*job);
        timing_stale_ = true;
        if (job->full_net != nullptr) {
          rooms[job->full_net].fails(job->full_cap);
        }
        if (!job->retry) {
          nextFix(*job);
        }
      }
    }
    std::erase_if(jobs,
                  [](const Job& job) { return job.stage == Stage::kDone; });
  }
}

std::vector<DrvRepair::Job*> DrvRepair::pickJobs(
    std::vector<Job>& jobs,
    const std::unordered_map<const sta::Pin*, NetRoom>& rooms)
{
  std::vector<Job*> picks;
  std::unordered_set<const sta::Pin*> taken;
  std::unordered_map<const sta::Pin*, float> added;
  enum class Fit
  {
    kYes,
    kLater,
    kNever
  };
  // Resized gates can share a fanin net if it has room for their input cap.
  auto fits = [&](const Job& job) {
    Fit fit = Fit::kYes;
    for (size_t i = 1; i < job.affected.size(); i++) {
      const sta::Pin* fanin = job.affected[i];
      auto room = rooms.find(fanin);
      if (room != rooms.end() && job.added_cap[i] >= room->second.fail) {
        return Fit::kNever;
      }
      auto other = added.find(fanin);
      if (taken.contains(fanin)
          || (room != rooms.end() && other != added.end()
              && other->second + job.added_cap[i] > room->second.limit)) {
        fit = Fit::kLater;
      }
    }
    return fit;
  };

  for (Job& job : jobs) {
    if (taken.contains(job.drvr) || added.contains(job.drvr)) {
      continue;
    }
    const DrvStatus status = checker_.check(job.drvr);
    if (job.stage != Stage::kDownsize && !status.needsRepair()) {
      failures_.erase(job.drvr);
      job.stage = Stage::kDone;
      continue;
    }
    Fit fit = Fit::kNever;
    while (fit == Fit::kNever && propose(job, status)) {
      // Resizing changes the load on the fanin nets.
      job.affected = job.cell ? affectedDrivers(job.drvr)
                              : std::vector<const sta::Pin*>{job.drvr};
      job.added_cap = addedCaps(job);
      fit = fits(job);
      if (fit == Fit::kNever) {
        failures_[job.drvr].resize = "a fanin net has no room for more load";
        job.next_cell++;
      }
    }
    if (fit == Fit::kNever) {
      job.stage = Stage::kDone;
      continue;
    }
    if (fit == Fit::kLater) {
      continue;
    }
    taken.insert(job.drvr);
    job.status.assign(1, status);
    job.slack.assign(1, driverSlack(job.drvr));
    for (size_t i = 1; i < job.affected.size(); i++) {
      added[job.affected[i]] += job.added_cap[i];
      job.status.push_back(checker_.check(job.affected[i]));
      job.slack.push_back(driverSlack(job.affected[i]));
    }
    picks.push_back(&job);
  }
  for (Job* job : picks) {
    job->total_cap.assign(job->affected.size(), 0.0f);
    for (size_t i = 1; i < job->affected.size(); i++) {
      job->total_cap[i] = added[job->affected[i]];
    }
  }
  return picks;
}

// Input cap the new cell adds to each fanin net.
std::vector<float> DrvRepair::addedCaps(const Job& job) const
{
  std::vector<float> added(job.affected.size(), 0.0f);
  if (job.cell == nullptr) {
    return added;
  }
  const sta::Scene* scene = sta_->scenes().front();
  std::unique_ptr<sta::InstancePinIterator> it(
      network_->pinIterator(network_->instance(job.drvr)));
  while (it->hasNext()) {
    const sta::Pin* pin = it->next();
    const sta::Net* net = network_->net(pin);
    if (net == nullptr || !network_->direction(pin)->isAnyInput()) {
      continue;
    }
    const sta::LibertyPort* port = network_->libertyPort(pin);
    const float cap
        = lib_.inputCap(job.cell->findLibertyPort(port->name()), scene)
          - lib_.inputCap(port, scene);
    for (size_t i = 1; i < job.affected.size(); i++) {
      if (network_->net(job.affected[i]) == net) {
        added[i] += cap;
      }
    }
  }
  return added;
}

bool DrvRepair::propose(Job& job, const DrvStatus& status)
{
  job.cell = nullptr;
  // Try cells that cost less than a single buffer before planning a tree.
  if (job.stage == Stage::kSmallCell) {
    if (findUpsize(job, status, 0.0f, min_buffer_area_)) {
      return true;
    }
    if (job.can_buffer) {
      job.plan = tree_.plan(job.drvr, status, block_->getDbUnitsPerMicron());
    }
    job.stage = Stage::kLargeCell;
  }
  const bool has_plan = job.plan.feasible && job.plan.buffers > 0;
  if (job.stage == Stage::kLargeCell) {
    // Upsize if it is cheaper than the buffer tree.
    const float tree_cost = has_plan ? job.plan.cost : kInf;
    if (findUpsize(job, status, min_buffer_area_, tree_cost)) {
      return true;
    }
    job.stage = Stage::kBuffer;
  }
  if (job.stage == Stage::kBuffer) {
    if (has_plan) {
      return true;
    }
    nextFix(job);
  }
  // Take any upsize that helps.
  if (job.stage == Stage::kAnyCell) {
    return findUpsize(job, status, 0.0f, kInf);
  }
  return job.stage == Stage::kDownsize && findDownsize(job, status);
}

bool DrvRepair::findUpsize(Job& job,
                           const DrvStatus& status,
                           float min_extra_area,
                           float max_extra_area)
{
  if (!job.can_resize || job.tries >= kMaxUpsizeTries) {
    return false;
  }
  const bool must_fix = job.stage != Stage::kAnyCell;
  if (must_fix && status.fanout_slack < 0.0f) {
    return false;
  }
  const sta::LibertyCell* cur
      = network_->libertyCell(network_->instance(job.drvr));
  const float cur_res = CellLibrary::driveResistance(cur);
  const std::vector<sta::LibertyCell*>& cells = lib_.equivCells(cur);
  std::vector<SceneLoad> loads;
  for (; job.next_cell < cells.size(); job.next_cell++) {
    sta::LibertyCell* cand = cells[job.next_cell];
    const float extra = cand->area() - cur->area();
    if (extra >= max_extra_area) {
      break;
    }
    if (cand == cur || extra < min_extra_area
        || CellLibrary::driveResistance(cand) >= cur_res) {
      continue;
    }
    if (must_fix) {
      if (loads.empty()) {
        loads = sceneLoads(job.drvr);
      }
      if (capBlocks(loads, job.drvr, cand)) {
        failures_[job.drvr].resize
            = "the load is over max_cap of the stronger cells";
        continue;
      }
      if (slewBlocks(loads, job.drvr, cand, status.slew_limit * kSlewGuess)) {
        failures_[job.drvr].resize = "max_slew is still violated";
        continue;
      }
    }
    job.cell = cand;
    return true;
  }
  return false;
}

bool DrvRepair::findDownsize(Job& job, const DrvStatus& status)
{
  if (!job.can_resize || status.needsRepair()
      || job.tries >= kMaxDownsizeTries) {
    return false;
  }
  const sta::LibertyCell* cur
      = network_->libertyCell(network_->instance(job.drvr));
  const std::vector<sta::LibertyCell*>& cells = lib_.equivCells(cur);
  const float slack = driverSlack(job.drvr);
  const std::vector<SceneLoad> loads = sceneLoads(job.drvr);
  for (; job.next_cell < cells.size(); job.next_cell++) {
    sta::LibertyCell* cand = cells[job.next_cell];
    if (cand->area() >= cur->area()) {
      break;
    }
    if (!capBlocks(loads, job.drvr, cand)
        && !slewBlocks(loads, job.drvr, cand, status.slew_limit)
        && slack - delayIncrease(loads, job.drvr, cand)
               >= std::min(slack, kRecoverSlack)) {
      job.cell = cand;
      return true;
    }
  }
  return false;
}

void DrvRepair::apply(Job& job)
{
  if (job.cell == nullptr) {
    job.new_drvrs = applyPlan(job.plan, job.drvr);
    return;
  }
  sta::Instance* inst = network_->instance(job.drvr);
  job.old_cell = network_->libertyCell(inst);
  job.new_drvrs.clear();
  editor_.swapMaster(db_network_->staToDb(inst), job.cell);
}

void DrvRepair::undo(Job& job)
{
  if (job.cell != nullptr) {
    editor_.swapMaster(db_network_->staToDb(network_->instance(job.drvr)),
                       job.old_cell);
    return;
  }
  odb::dbNet* net = db_network_->staToDb(network_->net(job.drvr));
  moveLoads(job.plan.root, net);
  std::erase(job.new_drvrs, nullptr);
  editor_.removeBuffers(job.new_drvrs);
}

void DrvRepair::moveLoads(const BtNodePtr& node, odb::dbNet* net)
{
  if (node->kind == BtNode::kLoad) {
    editor_.moveLoad(node->load, net);
    return;
  }
  moveLoads(node->a, net);
  if (node->kind == BtNode::kJunction) {
    moveLoads(node->b, net);
  }
}

void DrvRepair::nextFix(Job& job)
{
  if (job.stage == Stage::kBuffer) {
    job.stage = Stage::kAnyCell;
    job.next_cell = 0;
    job.tries = 0;
  } else {
    job.next_cell++;
    job.tries++;
  }
}

void DrvRepair::finish(Job& job)
{
  const Stage stage = job.stage;
  job.stage = Stage::kDone;
  switch (stage) {
    case Stage::kBuffer:
      buffered_nets_++;
      inserted_buffers_ += job.plan.buffers;
      failures_[job.drvr].buffer = "the inserted buffers are not enough";
      if (job.can_resize) {
        job.stage = Stage::kDownsize;
        job.next_cell = 0;
        job.tries = 0;
      }
      break;
    case Stage::kDownsize:
      downsized_++;
      break;
    case Stage::kAnyCell:
      upsized_++;
      failures_[job.drvr].resize
          = "the upsized cell is still not strong enough";
      break;
    default:
      upsized_++;
      failures_.erase(job.drvr);
      break;
  }
}

std::vector<DrvRepair::SceneLoad> DrvRepair::sceneLoads(
    const sta::Pin* drvr) const
{
  const sta::MinMax* max = sta::MinMax::max();
  const sta::Graph* graph = sta_->graph();
  const sta::LibertyPort* port = network_->libertyPort(drvr);
  std::vector<SceneLoad> loads;
  for (sta::Scene* scene : sta_->scenes()) {
    const sta::SceneSeq one{scene};
    auto worstSlew = [&](const sta::Pin* pin) {
      sta::Vertex* v = network_->isDriver(pin) ? graph->pinDrvrVertex(pin)
                                               : graph->pinLoadVertex(pin);
      return v ? sta::delayAsFloat(
                     sta_->slew(v, sta::RiseFallBoth::riseFall(), one, max))
               : 0.0f;
    };
    SceneLoad load;
    load.scene = scene;
    float limit, slack;
    const sta::RiseFall* rf = nullptr;
    const sta::Scene* sc = nullptr;
    sta_->checkCapacitance(drvr, one, max, load.cap, limit, slack, rf, sc);
    if (sc == nullptr) {
      load.cap = 0.0f;
    }
    load.drvr_slew = worstSlew(drvr);
    for (const sta::Pin* pin : checker_.netPins(drvr)) {
      load.load_slew = std::max(load.load_slew, worstSlew(pin));
    }
    std::unique_ptr<sta::InstancePinIterator> it(
        network_->pinIterator(network_->instance(drvr)));
    while (it->hasNext()) {
      const sta::Pin* pin = it->next();
      if (network_->direction(pin)->isAnyInput()) {
        load.in_slew = std::max(load.in_slew, worstSlew(pin));
      }
    }
    lib_.gateDelay(
        port, load.in_slew, load.cap, scene, load.table_delay, load.table_slew);
    loads.push_back(load);
  }
  return loads;
}

// Check the load against the max cap of cand, with 1% margin for output pin
// cap.
bool DrvRepair::capBlocks(const std::vector<SceneLoad>& loads,
                          const sta::Pin* drvr,
                          const sta::LibertyCell* cand) const
{
  const sta::LibertyPort* out
      = cand->findLibertyPort(network_->libertyPort(drvr)->name());
  return out != nullptr && std::ranges::any_of(loads, [&](const auto& load) {
           const float limit = lib_.capLimit(out, load.scene);
           return limit < kInf
                  && load.cap > limit * DrvChecker::kCapMargin * 1.01f;
         });
}

// Scale the driver slew by the table values and keep the wire part.
bool DrvRepair::slewBlocks(const std::vector<SceneLoad>& loads,
                           const sta::Pin* drvr,
                           const sta::LibertyCell* cand,
                           float limit) const
{
  const sta::LibertyPort* out
      = cand->findLibertyPort(network_->libertyPort(drvr)->name());
  if (out == nullptr || limit >= kInf) {
    return false;
  }
  return std::ranges::any_of(loads, [&](const SceneLoad& load) {
    if (load.table_slew <= 0.0f) {
      return false;
    }
    float delay, slew;
    lib_.gateDelay(out, load.in_slew, load.cap, load.scene, delay, slew);
    slew *= load.drvr_slew / load.table_slew;
    const float wire = std::max(
        load.load_slew * load.load_slew - load.drvr_slew * load.drvr_slew,
        0.0f);
    return std::sqrt(slew * slew + wire) > limit * DrvChecker::kSlewMargin;
  });
}

float DrvRepair::delayIncrease(const std::vector<SceneLoad>& loads,
                               const sta::Pin* drvr,
                               const sta::LibertyCell* cand) const
{
  const sta::LibertyPort* out
      = cand->findLibertyPort(network_->libertyPort(drvr)->name());
  if (out == nullptr) {
    return kInf;
  }
  float increase = -kInf;
  for (const SceneLoad& load : loads) {
    float delay, slew;
    lib_.gateDelay(out, load.in_slew, load.cap, load.scene, delay, slew);
    increase = std::max(increase, delay - load.table_delay);
  }
  return increase;
}

std::vector<const sta::Pin*> DrvRepair::affectedDrivers(
    const sta::Pin* drvr) const
{
  std::vector<const sta::Pin*> out{drvr};
  if (network_->isTopLevelPort(drvr)) {
    return out;
  }
  std::unique_ptr<sta::InstancePinIterator> it(
      network_->pinIterator(network_->instance(drvr)));
  while (it->hasNext()) {
    const sta::Pin* pin = it->next();
    if (!network_->direction(pin)->isAnyInput()) {
      continue;
    }
    if (const sta::Net* net = network_->net(pin)) {
      if (sta::PinSet* drivers = network_->drivers(net)) {
        for (const sta::Pin* d : *drivers) {
          if (std::ranges::find(out, d) == out.end()) {
            out.push_back(d);
          }
        }
      }
    }
  }
  return out;
}

float DrvRepair::driverSlack(const sta::Pin* drvr) const
{
  sta::Vertex* v = sta_->graph()->pinDrvrVertex(drvr);
  if (v == nullptr) {
    return kInf;
  }
  return sta::delayAsFloat(sta_->slack(v, sta::MinMax::max()));
}

void DrvRepair::update()
{
  est_->updateParasitics();
  sta_->findDelays();
  timing_stale_ = false;
}

void DrvRepair::ensureTimingValid()
{
  if (timing_stale_) {
    update();
  }
}

bool DrvRepair::accept(Job& job)
{
  Failure& failure = failures_[job.drvr];
  const char*& why = job.cell ? failure.resize : failure.buffer;
  auto reject = [&](const char* reason) {
    why = reason;
    return false;
  };
  job.full_net = nullptr;
  job.retry = false;

  const DrvStatus target = checker_.check(job.drvr);
  if (job.stage == Stage::kBuffer || job.stage == Stage::kAnyCell) {
    if (target.worstNormalized() <= job.status[0].worstNormalized() + 1e-6f) {
      return reject("the violation does not improve");
    }
  } else if (target.needsRepair()) {
    return reject(target.slew_slack < 0.0f  ? "max_slew is still violated"
                  : target.cap_slack < 0.0f ? "max_cap is still violated"
                                            : "max_fanout is still violated");
  }
  if (!noWorse(job.status[0], target)) {
    return reject("slew, cap or fanout gets worse on the net");
  }
  for (const sta::Pin* pin : job.new_drvrs) {
    if (pin == nullptr) {
      return reject("a buffer could not be inserted");
    }
    if (checker_.check(pin).needsRepair()) {
      return reject("the net of a new buffer has a violation");
    }
  }

  const float slack = driverSlack(job.drvr);
  if (job.stage == Stage::kDownsize
          ? slack < std::min(job.slack[0], kRecoverSlack)
          : slackWorse(job.slack[0], slack)) {
    return reject("setup slack gets worse");
  }
  for (size_t i = 1; i < job.affected.size(); i++) {
    const sta::Pin* fanin = job.affected[i];
    const bool drv_ok = noWorse(job.status[i], checker_.check(fanin));
    if (drv_ok && !slackWorse(job.slack[i], driverSlack(fanin))) {
      continue;
    }
    if (job.total_cap[i] > 0.0f) {
      job.full_net = fanin;
      job.full_cap = job.total_cap[i];
      // Try again with fewer resized gates on this net.
      job.retry = job.total_cap[i] > job.added_cap[i];
    }
    return reject(drv_ok ? "setup slack gets worse on a fanin net"
                         : "slew or cap gets worse on a fanin net");
  }
  return true;
}

std::vector<const sta::Pin*> DrvRepair::applyPlan(const BufferPlan& plan,
                                                  const sta::Pin* drvr)
{
  std::vector<const sta::Pin*> new_drvrs;
  odb::dbNet* net = db_network_->staToDb(network_->net(drvr));
  applyNode(plan.root, net, new_drvrs);
  return new_drvrs;
}

void DrvRepair::applyNode(const BtNodePtr& node,
                          odb::dbNet* net,
                          std::vector<const sta::Pin*>& new_drvrs)
{
  switch (node->kind) {
    case BtNode::kLoad:
      editor_.moveLoad(node->load, net);
      break;
    case BtNode::kJunction:
      applyNode(node->a, net, new_drvrs);
      applyNode(node->b, net, new_drvrs);
      break;
    case BtNode::kBuffer: {
      odb::dbNet* out_net = nullptr;
      const sta::Pin* out_pin
          = editor_.insertBuffer(net, node->buffer, node->loc, out_net);
      new_drvrs.push_back(out_pin);
      if (out_pin != nullptr) {
        applyNode(node->a, out_net, new_drvrs);
      }
      break;
    }
  }
}

void DrvRepair::legalize()
{
  if (inserted_buffers_ > 0 || upsized_ > 0 || downsized_ > 0) {
    opendp_->detailedPlacementQuiet();
  }
}

}  // namespace opt
