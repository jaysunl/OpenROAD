// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include <omp.h>

#include <algorithm>
#include <cstdlib>
#include <memory>
#include <new>
#include <vector>

#include "Sizer.h"
#include "SizerImpl.h"
#include "SizingGraph.h"
#include "Timer.h"
#include "TimerImpl.h"
#include "TimerKernels.h"
#include "TimerSteps.h"
#include "TimingGraph.h"

namespace opt {

std::vector<float> Timer::endpointSlacks()
{
  const std::vector<float> end_slack = endSlacks();
  std::vector<float> slacks(
      static_cast<size_t>(graph_.num_endpoints) * graph_.num_aps, kNoValue);
  for (size_t i = 0; i < graph_.ends.size(); i++) {
    const TimingEnd& end = graph_.ends[i];
    float& slack
        = slacks[static_cast<size_t>(end.endpoint) * graph_.num_aps + end.ap];
    slack = std::min(slack, end_slack[i]);
  }
  return slacks;
}

std::vector<float> Timer::tnsWeights()
{
  std::vector<float> weights = endpointSlacks();
  for (float& weight : weights) {
    weight = weight < 0.0f ? 1.0f : 0.0f;
  }
  return weights;
}

std::vector<TimerSummary> Timer::summary()
{
  const std::vector<float> slacks = endpointSlacks();
  std::vector<TimerSummary> summary(graph_.num_aps);
  for (int ap = 0; ap < graph_.num_aps; ap++) {
    TimerSummary& s = summary[ap];
    s.wns = kNoValue;
    for (size_t i = ap; i < slacks.size(); i += graph_.num_aps) {
      s.wns = std::min<double>(s.wns, slacks[i]);
      s.tns += std::min(slacks[i], 0.0f);
    }
  }
  return summary;
}

namespace {

class CpuBackend
{
 public:
  explicit CpuBackend(int threads) : threads_(std::max(threads, 1)) {}

  template <class T>
  const T* input(const std::vector<T>& values)
  {
    return values.data();
  }

  template <class T>
  void allocate(T*& pointer, size_t count)
  {
    void* memory = std::calloc(std::max<size_t>(count, 1), sizeof(T));
    if (memory == nullptr) {
      throw std::bad_alloc();
    }
    memory_.emplace_back(memory, &std::free);
    pointer = static_cast<T*>(memory);
  }

  template <class T>
  void write(T* to, const std::vector<T>& from)
  {
    std::ranges::copy(from, to);
  }
  template <class T>
  std::vector<T> read(const T* from, size_t count)
  {
    return std::vector<T>(from, from + count);
  }
  void wait() {}

  template <class Step, class View>
  void run(const View& view, int begin, int end, int inner)
  {
    constexpr int kChunk = 32;
#pragma omp parallel for schedule(dynamic, kChunk) \
    num_threads(threads_) if (end - begin > kChunk)
    for (int i = begin; i < end; i++) {
      for (int k = 0; k < inner; k++) {
        Step::run(view, i, k);
      }
    }
  }

 private:
  int threads_;
  std::vector<std::unique_ptr<void, decltype(&std::free)>> memory_;
};

}  // namespace

std::unique_ptr<Timer> makeTimerCpu(const TimingGraph& graph, int threads)
{
  return std::make_unique<TimerImpl<CpuBackend>>(graph, threads);
}

std::unique_ptr<Sizer> makeSizerCpu(const TimingGraph& graph,
                                    const SizingGraph& sizing,
                                    int threads)
{
  return std::make_unique<SizerImpl<CpuBackend>>(graph, sizing, threads);
}

#ifndef ENABLE_OPT_CUDA
std::unique_ptr<Timer> makeTimerCuda(const TimingGraph&)
{
  return nullptr;
}

std::unique_ptr<Sizer> makeSizerCuda(const TimingGraph&, const SizingGraph&)
{
  return nullptr;
}
#endif

}  // namespace opt
