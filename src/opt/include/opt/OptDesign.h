// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#pragma once

#include <memory>
#include <string>

namespace odb {
class dbDatabase;
class dbBlock;
}  // namespace odb
namespace sta {
class dbSta;
}
namespace dpl {
class Opendp;
}
namespace est {
class EstimateParasitics;
}
namespace utl {
class Logger;
}

namespace opt {

class CellLibrary;
class DrvRepair;
class TimingRepair;

struct Options
{
  std::string command;    // as typed, for the log
  std::string mode;       // prefix of new instance and net names
  bool drv_only = false;  // skip setup and hold
  // Setup moves.
  bool swap_cells = true;
  bool swap_pins = true;
  bool buffer = true;
  bool shift = true;
  bool gpu = false;
  int max_iterations = 0;
  bool verbose = false;
};

class OptDesign
{
 public:
  OptDesign(odb::dbDatabase* db,
            sta::dbSta* sta,
            dpl::Opendp* opendp,
            est::EstimateParasitics* estimate_parasitics,
            utl::Logger* logger);
  ~OptDesign();

  void run(const Options& options);
  // Compares the sizing timer with OpenSTA.
  void checkTimer(int threads);

  CellLibrary& cellLibrary() { return *cell_library_; }

 private:
  odb::dbBlock* getBlock();

  void repairDrv(const Options& options);
  bool repairSetup(const Options& options);
  void repairHold();

  odb::dbDatabase* db_ = nullptr;
  sta::dbSta* sta_ = nullptr;
  dpl::Opendp* opendp_ = nullptr;
  est::EstimateParasitics* estimate_parasitics_ = nullptr;
  utl::Logger* logger_ = nullptr;

  std::unique_ptr<CellLibrary> cell_library_;
  std::unique_ptr<DrvRepair> drv_repair_;
  std::unique_ptr<TimingRepair> timing_repair_;
};

}  // namespace opt
