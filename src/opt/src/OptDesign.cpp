// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include "opt/OptDesign.h"

#include <chrono>
#include <memory>

#include "CellLibrary.h"
#include "DrvRepair.h"
#include "TimerCheck.h"
#include "TimingRepair.h"
#include "db_sta/dbSta.hh"
#include "odb/db.h"
#include "utl/Logger.h"

namespace opt {

OptDesign::OptDesign(odb::dbDatabase* db,
                     sta::dbSta* sta,
                     dpl::Opendp* opendp,
                     est::EstimateParasitics* estimate_parasitics,
                     utl::Logger* logger)
    : db_(db),
      sta_(sta),
      opendp_(opendp),
      estimate_parasitics_(estimate_parasitics),
      logger_(logger),
      cell_library_(std::make_unique<CellLibrary>(sta)),
      drv_repair_(std::make_unique<DrvRepair>(db,
                                              sta,
                                              estimate_parasitics,
                                              opendp,
                                              logger,
                                              *cell_library_)),
      timing_repair_(std::make_unique<TimingRepair>(db,
                                                    sta,
                                                    estimate_parasitics,
                                                    opendp,
                                                    logger,
                                                    *cell_library_))
{
}

OptDesign::~OptDesign() = default;

odb::dbBlock* OptDesign::getBlock()
{
  odb::dbChip* chip = db_->getChip();
  if (chip == nullptr || chip->getBlock() == nullptr) {
    logger_->error(utl::OPT, 1, "No design loaded.");
  }
  return chip->getBlock();
}

namespace {
using Clock = std::chrono::steady_clock;

double secondsSince(const Clock::time_point& start)
{
  return std::chrono::duration<double>(Clock::now() - start).count();
}

}  // namespace

void OptDesign::run(const Options& options)
{
  const Clock::time_point run_start = Clock::now();
  odb::dbBlock* block = getBlock();
  logger_->info(utl::OPT,
                2,
                "Running {} on {} ({} instances).",
                options.command,
                block->getName(),
                block->getInsts().size());

  auto runPhase = [&](const char* name, auto&& phase) {
    const Clock::time_point start = Clock::now();
    logger_->info(utl::OPT, 3, "Begin {} fixing.", name);
    phase();
    logger_->info(utl::OPT,
                  4,
                  "End {} fixing (total runtime {:.2f} s).",
                  name,
                  secondsSince(start));
  };
  runPhase("DRV", [&] { repairDrv(options); });
  if (!options.drv_only) {
    bool loaded = false;
    runPhase("setup", [&] { loaded = repairSetup(options); });
    if (loaded) {
      runPhase("hold", [&] { repairHold(); });
      drv_repair_->fixNewViolations();
    }
  }

  logger_->info(utl::OPT,
                8,
                "opt_design total runtime: {:.2f} s.",
                secondsSince(run_start));
}

void OptDesign::checkTimer(int threads)
{
  getBlock();
  opt::checkTimer(sta_, estimate_parasitics_, logger_, threads);
}

void OptDesign::repairDrv(const Options& options)
{
  drv_repair_->run(options.mode, options.max_iterations, options.verbose);
}

bool OptDesign::repairSetup(const Options& options)
{
  if (!timing_repair_->begin(options.mode,
                             {.swap_cells = options.swap_cells,
                              .swap_pins = options.swap_pins,
                              .buffer = options.buffer,
                              .shift = options.shift,
                              .gpu = options.gpu})) {
    return false;
  }
  timing_repair_->fixSetup(options.max_iterations);
  return true;
}

void OptDesign::repairHold()
{
  timing_repair_->fixHold();
  timing_repair_->finish();
}

}  // namespace opt
