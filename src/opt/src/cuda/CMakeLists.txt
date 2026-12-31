# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026, The OpenROAD Authors

# nvcc does not accept the host compiler options of the other modules.
set_directory_properties(PROPERTIES COMPILE_OPTIONS "" COMPILE_DEFINITIONS "")

if (NOT CMAKE_CUDA_ARCHITECTURES)
  set(CMAKE_CUDA_ARCHITECTURES 80)
endif()

add_library(opt_cuda STATIC TimerCuda.cu)

target_include_directories(opt_cuda PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/..)

target_compile_options(opt_cuda PRIVATE --expt-relaxed-constexpr)

set_target_properties(opt_cuda PROPERTIES
  CUDA_STANDARD 20
  CUDA_STANDARD_REQUIRED ON
  CUDA_RUNTIME_LIBRARY Static
  POSITION_INDEPENDENT_CODE ON
)
