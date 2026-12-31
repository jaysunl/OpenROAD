// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include <cuda_runtime.h>

#include <algorithm>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "Sizer.h"
#include "SizerImpl.h"
#include "SizingGraph.h"
#include "Timer.h"
#include "TimerImpl.h"
#include "TimerSteps.h"
#include "TimingGraph.h"

namespace opt {

namespace {

// Leaves out display GPUs.
constexpr size_t kMinMemory = size_t{8} << 30;

void check(cudaError_t error)
{
  if (error != cudaSuccess) {
    throw std::runtime_error(std::string("CUDA: ") + cudaGetErrorString(error));
  }
}

template <class Step, class View>
__global__ void runStep(View view, int begin, int inner, int count)
{
  const int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i < count) {
    Step::run(view, begin + i / inner, i % inner);
  }
}

class CudaBackend
{
 public:
  CudaBackend() { check(cudaStreamCreate(&stream_)); }
  ~CudaBackend()
  {
    cudaStreamSynchronize(stream_);
    for (void* memory : memory_) {
      cudaFree(memory);
    }
    cudaStreamDestroy(stream_);
  }
  CudaBackend(const CudaBackend&) = delete;
  CudaBackend& operator=(const CudaBackend&) = delete;

  template <class T>
  const T* input(const std::vector<T>& values)
  {
    T* pointer;
    allocate(pointer, values.size());
    write(pointer, values);
    return pointer;
  }

  template <class T>
  void allocate(T*& pointer, size_t count)
  {
    void* memory;
    const size_t bytes = std::max<size_t>(count, 1) * sizeof(T);
    check(cudaMalloc(&memory, bytes));
    memory_.push_back(memory);
    check(cudaMemsetAsync(memory, 0, bytes, stream_));
    pointer = static_cast<T*>(memory);
  }

  template <class T>
  void write(T* to, const std::vector<T>& from)
  {
    check(cudaMemcpyAsync(to,
                          from.data(),
                          from.size() * sizeof(T),
                          cudaMemcpyHostToDevice,
                          stream_));
    wait();
  }
  template <class T>
  std::vector<T> read(const T* from, size_t count)
  {
    std::vector<T> to(count);
    check(cudaMemcpyAsync(
        to.data(), from, count * sizeof(T), cudaMemcpyDeviceToHost, stream_));
    wait();
    return to;
  }
  void wait() { check(cudaStreamSynchronize(stream_)); }

  template <class Step, class View>
  void run(const View& view, int begin, int end, int inner)
  {
    constexpr int kBlockSize = 128;
    const int count = (end - begin) * inner;
    runStep<Step>
        <<<(count + kBlockSize - 1) / kBlockSize, kBlockSize, 0, stream_>>>(
            view, begin, inner, count);
    check(cudaGetLastError());
  }

 private:
  cudaStream_t stream_;
  std::vector<void*> memory_;
};

// Selects the first GPU that the kernels are compiled for.
bool selectDevice()
{
  int devices = 0;
  if (cudaGetDeviceCount(&devices) != cudaSuccess) {
    return false;
  }
  for (int i = 0; i < devices; i++) {
    cudaDeviceProp properties;
    if (cudaGetDeviceProperties(&properties, i) == cudaSuccess
        && properties.major >= 8 && properties.totalGlobalMem >= kMinMemory) {
      return cudaSetDevice(i) == cudaSuccess;
    }
  }
  return false;
}

}  // namespace

std::unique_ptr<Timer> makeTimerCuda(const TimingGraph& graph)
{
  if (!selectDevice()) {
    return nullptr;
  }
  return std::make_unique<TimerImpl<CudaBackend>>(graph);
}

std::unique_ptr<Sizer> makeSizerCuda(const TimingGraph& graph,
                                     const SizingGraph& sizing)
{
  if (!selectDevice()) {
    return nullptr;
  }
  return std::make_unique<SizerImpl<CudaBackend>>(graph, sizing);
}

}  // namespace opt
