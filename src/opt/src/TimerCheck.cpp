// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include "TimerCheck.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <functional>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "Timer.h"
#include "TimerKernels.h"
#include "TimingGraph.h"
#include "db_sta/dbNetwork.hh"
#include "db_sta/dbSta.hh"
#include "est/EstimateParasitics.h"
#include "sta/Delay.hh"
#include "sta/Graph.hh"
#include "sta/MinMax.hh"
#include "sta/Scene.hh"
#include "sta/Transition.hh"
#include "utl/Logger.h"

namespace opt {

namespace {

using Clock = std::chrono::steady_clock;

double secondsSince(const Clock::time_point& start)
{
  return std::chrono::duration<double>(Clock::now() - start).count();
}

struct Error
{
  size_t count = 0;
  double sum = 0.0;
  double max = 0.0;
  size_t worst = 0;

  void add(double value, double reference, size_t index)
  {
    const double error = std::abs(value - reference);
    count++;
    sum += error;
    if (error > max) {
      max = error;
      worst = index;
    }
  }
  double mean() const { return count ? sum / count : 0.0; }
};

// Best runtime of a few runs.
template <class Func>
double timeRuns(Timer& timer, Func&& func)
{
  constexpr int kRuns = 5;
  constexpr double kMaxTime = 5.0;
  double best = 1e30;
  double total = 0.0;
  for (int i = 0; i < kRuns && total < kMaxTime; i++) {
    const Clock::time_point start = Clock::now();
    func();
    timer.wait();
    const double time = secondsSince(start);
    best = std::min(best, time);
    total += time;
  }
  return best;
}

double timeUpdate(Timer& timer)
{
  return timeRuns(timer, [&] { timer.update(); });
}

double timeGradients(Timer& timer, const std::vector<float>& weights)
{
  return timeRuns(timer, [&] { timer.findGradients(weights); });
}

double maxError(const std::vector<float>& a, const std::vector<float>& b)
{
  double error = 0.0;
  for (size_t i = 0; i < a.size(); i++) {
    error = std::max<double>(error, std::abs(a[i] - b[i]));
  }
  return error;
}

// Total error relative to the total value.
double relativeError(const std::vector<float>& a, const std::vector<float>& b)
{
  double error = 0.0;
  double sum = 0.0;
  for (size_t i = 0; i < a.size(); i++) {
    error += std::abs(static_cast<double>(a[i]) - b[i]);
    sum += std::abs(b[i]);
  }
  return sum > 0.0 ? error / sum : error;
}

// Compare the pin cap gradients with finite differences of TNS.
void checkGradients(Timer& timer, int samples, utl::Logger* logger)
{
  constexpr double kPs = 1e12;
  constexpr double kStep = 0.001;
  const TimingGraph& graph = timer.graph();
  const int values = graph.valuesPerPin();
  const std::vector<float>& caps = graph.pin_cap;
  timer.update();
  timer.findGradients(timer.tnsWeights());
  const std::vector<float> grad = timer.gradients().pin_cap;

  auto measure = [&](std::vector<float>& changed) {
    timer.setPinCaps(changed);
    timer.update();
    return timer.summary();
  };
  auto predict = [&](const std::vector<float>& changed, int ap) {
    double sum = 0.0;
    for (size_t i = 2 * ap; i < caps.size(); i += values) {
      sum += static_cast<double>(grad[i])
                 * (static_cast<double>(changed[i]) - caps[i])
             + static_cast<double>(grad[i + 1])
                   * (static_cast<double>(changed[i + 1]) - caps[i + 1]);
    }
    return sum;
  };

  for (int ap = 0; ap < graph.num_aps; ap++) {
    // Sample pins from the larger half of the gradients.
    std::vector<std::pair<double, int>> pins;
    for (int i = 0; i < graph.num_loads; i++) {
      const size_t k = static_cast<size_t>(i) * values + 2 * ap;
      const double effect
          = std::abs(static_cast<double>(grad[k]) * caps[k]
                     + static_cast<double>(grad[k + 1]) * caps[k + 1]);
      if (effect > 0.0) {
        pins.emplace_back(effect, i);
      }
    }
    std::ranges::sort(pins, std::greater<>());
    double total = 0.0;
    for (const auto& [effect, pin] : pins) {
      total += effect;
    }
    size_t count = 0;
    for (double sum = 0.0; count < pins.size() && sum < total / 2; count++) {
      sum += pins[count].first;
    }
    pins.resize(count);

    std::vector<double> errors;
    const int stride = std::max<int>(count / samples, 1);
    for (size_t i = 0; i < count; i += stride) {
      const size_t k = static_cast<size_t>(pins[i].second) * values + 2 * ap;
      std::vector<float> up = caps;
      std::vector<float> down = caps;
      for (size_t j = k; j < k + 2; j++) {
        up[j] *= 1.0 + kStep;
        down[j] *= 1.0 - kStep;
      }
      const double change = measure(up)[ap].tns - measure(down)[ap].tns;
      const double predicted = predict(up, ap) - predict(down, ap);
      errors.push_back(std::abs(change - predicted) / std::abs(predicted));
    }

    std::vector<float> up = caps;
    std::vector<float> down = caps;
    for (size_t i = 0; i < caps.size(); i++) {
      up[i] *= 1.001;
      down[i] *= 0.999;
    }
    const double change = measure(up)[ap].tns - measure(down)[ap].tns;
    const double predicted = predict(up, ap) - predict(down, ap);
    std::ranges::sort(errors);
    logger->report(
        "gradient ap {}: {} pins, error median {:.2f}% p90 {:.2f}% max "
        "{:.2f}% | all caps +-0.1%: TNS change {:.4f} ps, predicted {:.4f} ps",
        ap,
        errors.size(),
        errors.empty() ? 0.0 : errors[errors.size() / 2] * 100,
        errors.empty() ? 0.0 : errors[errors.size() * 9 / 10] * 100,
        errors.empty() ? 0.0 : errors.back() * 100,
        change * kPs,
        predicted * kPs);
  }
  timer.setPinCaps(caps);
}

}  // namespace

void checkTimer(sta::dbSta* sta,
                est::EstimateParasitics* estimate_parasitics,
                utl::Logger* logger,
                int threads)
{
  constexpr double kPs = 1e12;
  if (estimate_parasitics->isIncrementalParasiticsEnabled()) {
    estimate_parasitics->updateParasitics();
  }
  Clock::time_point start = Clock::now();
  sta->delaysInvalid();
  sta->updateTiming(true);
  const double sta_time = secondsSince(start);

  start = Clock::now();
  const TimingGraph graph = makeTimingGraph(sta, estimate_parasitics, logger);
  const double extract_time = secondsSince(start);

  const std::unique_ptr<Timer> single = makeTimerCpu(graph, 1);
  const double single_time = timeUpdate(*single);
  const std::unique_ptr<Timer> timer = makeTimerCpu(graph, threads);
  const double threaded_time = timeUpdate(*timer);
  TimerResults results = timer->results();
  const bool same = single->endSlacks() == results.end_slack
                    && single->results().pin_slew == results.pin_slew;

  logger->report(
      "graph: {} drivers, {} loads, {} arcs, {} rc nodes, {} tables, {} "
      "levels, {} endpoints, {} ends, {} path classes",
      graph.num_drivers,
      graph.num_loads,
      graph.arcs.size(),
      graph.nodes.parent.size(),
      graph.tables.size(),
      graph.level_begin.size() - 1,
      graph.num_endpoints,
      graph.ends.size(),
      graph.num_classes);
  logger->report(
      "runtime: OpenSTA full update {:.3f} s, extraction {:.3f} s, timer "
      "{:.4f} s with 1 thread, {:.4f} s with {} threads{}",
      sta_time,
      extract_time,
      single_time,
      threaded_time,
      threads,
      same ? "" : " (RESULTS DIFFER)");

  const std::vector<float> weights = timer->tnsWeights();
  const double single_gradient_time = timeGradients(*single, weights);
  const double gradient_time = timeGradients(*timer, weights);
  logger->report(
      "gradients: {:.4f} s with 1 thread, {:.4f} s with {} threads{}",
      single_gradient_time,
      gradient_time,
      threads,
      single->gradients().pin_cap == timer->gradients().pin_cap
          ? ""
          : " (RESULTS DIFFER)");

  start = Clock::now();
  const std::unique_ptr<Timer> cuda = makeTimerCuda(graph);
  if (cuda != nullptr) {
    cuda->wait();
    const double upload_time = secondsSince(start);
    const double cuda_time = timeUpdate(*cuda);
    const double cuda_gradient_time = timeGradients(*cuda, weights);
    const TimerResults cpu_results = std::move(results);
    results = cuda->results();
    const TimerGradients cpu_gradients = timer->gradients();
    const TimerGradients gradients = cuda->gradients();
    logger->report(
        "GPU: upload {:.3f} s, timer {:.4f} s, gradients {:.4f} s | largest "
        "difference to the CPU: end slack {:.6f} ps, slew {:.6f} ps | "
        "gradient difference: pin cap {:.2e}, arc delay {:.2e}, arc slew "
        "{:.2e}",
        upload_time,
        cuda_time,
        cuda_gradient_time,
        maxError(results.end_slack, cpu_results.end_slack) * kPs,
        maxError(results.pin_slew, cpu_results.pin_slew) * kPs,
        relativeError(gradients.pin_cap, cpu_gradients.pin_cap),
        relativeError(gradients.arc_delay, cpu_gradients.arc_delay),
        relativeError(gradients.arc_slew, cpu_gradients.arc_slew));
  } else {
    logger->report("GPU: not available");
  }

  const std::vector<TimerSummary> summary
      = cuda != nullptr ? cuda->summary() : timer->summary();
  const sta::dbNetwork* network = sta->getDbNetwork();
  const int values = graph.valuesPerPin();
  logger->report(
      "scene check |        WNS (ps) sta/opt |         TNS (ps) sta/opt | end "
      "slack error (ps) mean/max | load slew error (ps) mean/max | worst end");
  for (const sta::Scene* scene : sta->scenes()) {
    for (const sta::MinMax* min_max : sta::MinMax::range()) {
      const int ap = scene->dcalcAnalysisPtIndex(min_max);
      Error end_error;
      for (size_t i = 0; i < graph.ends.size(); i++) {
        if (graph.ends[i].ap == ap) {
          end_error.add(results.end_slack[i], graph.end_sta_slack[i], i);
        }
      }
      Error slew_error;
      for (int i = 0; i < graph.num_loads; i++) {
        for (const sta::RiseFall* rf : sta::RiseFall::range()) {
          const double slew = sta::delayAsFloat(
              sta->graph()->slew(graph.pin_vertices[i], rf, ap));
          const double ours = results.pin_slew[static_cast<size_t>(i) * values
                                               + 2 * ap + rf->index()];
          if (std::abs(slew) < 1.0 && std::abs(ours) < 1.0) {
            slew_error.add(ours, slew, i);
          }
        }
      }
      sta::Slack wns;
      sta::Vertex* wns_vertex;
      sta->worstSlack(scene, min_max, wns, wns_vertex);
      const sta::Slack tns = sta->totalNegativeSlack(scene, min_max);
      std::string worst;
      if (end_error.count > 0) {
        const TimingEnd& end = graph.ends[end_error.worst];
        worst
            = std::string(network->pathName(graph.pin_vertices[end.pin]->pin()))
              + (end.rf == 0 ? " ^" : " v") + " class "
              + std::to_string(end.path_class);
      }
      logger->report(
          "{:5} {:5} | {:11.3f} {:11.3f} | {:12.2f} {:12.2f} | {:.5f} {:.4f} | "
          "{:.5f} {:.4f} | {}",
          scene->name(),
          min_max == sta::MinMax::max() ? "setup" : "hold",
          sta::delayAsFloat(wns) * kPs,
          summary[ap].wns * kPs,
          sta::delayAsFloat(tns) * kPs,
          summary[ap].tns * kPs,
          end_error.mean() * kPs,
          end_error.max * kPs,
          slew_error.mean() * kPs,
          slew_error.max * kPs,
          worst);
    }
  }

  Timer& checked = cuda != nullptr ? *cuda : *timer;
  // Tighter tolerances are lost in table rounding.
  checked.setTolerance(1e-5);
  checkGradients(checked, cuda != nullptr ? 100 : 20, logger);
}

}  // namespace opt
