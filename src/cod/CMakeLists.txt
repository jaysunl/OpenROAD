# SPDX-License-Identifier: BSD-3-Clause

include("openroad")

swig_lib(NAME      cod
         NAMESPACE cod
         I_FILE    src/cod.i
         SCRIPTS   src/cod.tcl
)

target_sources(cod
  PRIVATE
    src/ClockOptDesign.cpp
    src/MakeClockOptDesign.cpp
)

target_include_directories(cod
  PUBLIC
    include
  PRIVATE
    src
)

target_link_libraries(cod
  PRIVATE
    ${TCL_LIBRARY}
    odb
    utl_lib
    OpenSTA
    dbSta_lib
    dpl_lib
    est_lib
)

messages(
  TARGET cod
)