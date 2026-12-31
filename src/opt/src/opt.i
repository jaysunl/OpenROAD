// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

%{
#include "ord/OpenRoad.hh"
#include "opt/OptDesign.h"
#include "CellLibrary.h"
#include "sta/Liberty.hh"

using sta::LibertyCell;
%}

%include "../../Exception.i"
%include "tcl/StaTclTypes.i"

%inline %{

namespace opt {

void run_cmd(const char* command,
             const char* mode,
             bool drv_only,
             bool swap_cells,
             bool swap_pins,
             bool buffer,
             bool shift,
             bool gpu,
             int max_iterations,
             bool verbose)
{
  opt::Options options;
  options.command = command;
  options.mode = mode;
  options.drv_only = drv_only;
  options.swap_cells = swap_cells;
  options.swap_pins = swap_pins;
  options.buffer = buffer;
  options.shift = shift;
  options.gpu = gpu;
  options.max_iterations = max_iterations;
  options.verbose = verbose;
  ord::OpenRoad::openRoad()->getOptDesign()->run(options);
}

void check_timer(int threads)
{
  ord::OpenRoad::openRoad()->getOptDesign()->checkTimer(threads);
}

void set_dont_use(LibertyCell* lib_cell, bool dont_use)
{
  ord::OpenRoad::openRoad()->getOptDesign()->cellLibrary().setDontUse(
      lib_cell, dont_use);
}

void reset_dont_use()
{
  ord::OpenRoad::openRoad()->getOptDesign()->cellLibrary().resetDontUse();
}

}  // namespace opt

%}  // inline
