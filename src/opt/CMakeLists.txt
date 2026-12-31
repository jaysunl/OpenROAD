# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026, The OpenROAD Authors

include("openroad")
find_package(OpenMP REQUIRED)

swig_lib(NAME          opt
         NAMESPACE     opt
         I_FILE        src/opt.i
         SCRIPTS       src/opt.tcl
         SWIG_INCLUDES ${OPENSTA_HOME}
)

target_sources(opt
  PRIVATE
    src/OptDesign.cpp
    src/MakeOptDesign.cpp
    src/CellLibrary.cpp
    src/DrvChecker.cpp
    src/BufferTree.cpp
    src/NetlistEditor.cpp
    src/DrvRepair.cpp
    src/ModelTables.cpp
    src/TimingGraph.cpp
    src/TimerCpu.cpp
    src/TimerCheck.cpp
    src/SizingGraph.cpp
    src/TimingRepair.cpp
    src/HoldRepair.cpp
    src/NetGraph.cpp
    src/RcTree.cpp
    src/SiteGrid.cpp
)

target_include_directories(opt
  PUBLIC
    include
  PRIVATE
    src
)

target_link_libraries(opt
  PRIVATE
    ${TCL_LIBRARY}
    odb
    utl_lib
    OpenSTA
    dbSta_lib
    dpl_lib
    est_lib
    OpenMP::OpenMP_CXX
)

messages(
  TARGET opt
)

if (ENABLE_OPT_CUDA)
  add_subdirectory(src/cuda)
  target_compile_definitions(opt PRIVATE ENABLE_OPT_CUDA)
  target_link_libraries(opt PRIVATE opt_cuda)
endif()

if(ENABLE_TESTS)
  add_subdirectory(test)
endif()
