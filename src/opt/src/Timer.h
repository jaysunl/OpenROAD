// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#pragma once

#include <memory>
#include <vector>

#include "GraphPatch.h"
#include "TimingGraph.h"

namespace opt {

struct TimerResults
{
  std::vector<float> pin_slew;        // [pin][ap][rf]
  std::vector<float> pin_arrival;     // [pin][ap][rf][class]
  std::vector<float> driver_slew;     // [driver][ap][rf]
  std::vector<float> driver_arrival;  // [driver][ap][rf][class]
  std::vector<float> arc_delay;       // [arc][ap]
  std::vector<float> end_slack;       // [end]
};

struct TimerGradients
{
  std::vector<float> pin_cap;         // [load][ap][rf]
  std::vector<float> pin_slew;        // [load][ap][rf]
  std::vector<float> pin_arrival;     // [load][ap][rf][class]
  std::vector<float> pin_required;    // [load][ap][rf][class], not a gradient
  std::vector<float> driver_arrival;  // [driver][ap][rf][class]
  std::vector<float> arc_delay;       // [arc][ap]
  std::vector<float> arc_slew;        // [arc][ap]
};

struct TimerSummary
{
  double tns = 0.0;
  double wns = 0.0;  // worst endpoint slack, positive when timing is met
};

// Find the timing of a graph and its gradients.
class Timer
{
 public:
  explicit Timer(const TimingGraph& graph) : graph_(graph) {}
  virtual ~Timer() = default;

  virtual void update() = 0;
  // Gradients of the weighted sum of endpoint slacks at the last update.
  // Weights are [endpoint][ap].
  virtual void findGradients(const std::vector<float>& endpoint_weights) = 0;
  // Wait until all work is done.
  virtual void wait() = 0;

  // Change nets. Timing is updated by the next update.
  virtual void edit(const GraphPatch& patch) = 0;
  virtual void setPinCaps(const std::vector<float>& caps) = 0;
  // Relative tolerance of the delay calculation. STA uses 0.01.
  virtual void setTolerance(double tolerance) = 0;
  // Spreads the gradient over all arrivals of a driver that are about this
  // close to the worst one. With 0 only the worst one counts.
  virtual void setSmoothing(float seconds) = 0;

  virtual TimerResults results() = 0;
  virtual TimerGradients gradients() = 0;
  virtual std::vector<float> endSlacks() = 0;

  const TimingGraph& graph() const { return graph_; }
  // Worst slack of each endpoint, [endpoint][ap].
  std::vector<float> endpointSlacks();
  std::vector<TimerSummary> summary();
  // Weights to get the TNS gradients.
  std::vector<float> tnsWeights();

 protected:
  const TimingGraph& graph_;
};

std::unique_ptr<Timer> makeTimerCpu(const TimingGraph& graph, int threads);
// Null without a usable GPU, or when built without ENABLE_OPT_CUDA.
std::unique_ptr<Timer> makeTimerCuda(const TimingGraph& graph);

}  // namespace opt
