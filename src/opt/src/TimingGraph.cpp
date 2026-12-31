// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include "TimingGraph.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <memory>
#include <numeric>
#include <unordered_map>
#include <utility>
#include <vector>

#include "ModelTables.h"
#include "RcTree.h"
#include "TimerKernels.h"
#include "db_sta/dbNetwork.hh"
#include "db_sta/dbSta.hh"
#include "est/EstimateParasitics.h"
#include "est/SteinerTree.h"
#include "odb/db.h"
#include "sta/ClkNetwork.hh"
#include "sta/Delay.hh"
#include "sta/Graph.hh"
#include "sta/Liberty.hh"
#include "sta/MinMax.hh"
#include "sta/Mode.hh"
#include "sta/Parasitics.hh"
#include "sta/Path.hh"
#include "sta/PathEnd.hh"
#include "sta/PortDirection.hh"
#include "sta/Scene.hh"
#include "sta/Sdc.hh"
#include "sta/Search.hh"
#include "sta/SearchPred.hh"
#include "sta/TableModel.hh"
#include "sta/TimingArc.hh"
#include "sta/TimingRole.hh"
#include "sta/Transition.hh"
#include "sta/Variables.hh"
#include "sta/VisitPathEnds.hh"
#include "utl/Logger.h"

namespace opt {

namespace {

struct PathClass
{
  const sta::ClockEdge* clk_edge;
  // Arrivals are relative to the launching clock arrival.
  bool ignores_latency;

  bool operator==(const PathClass&) const = default;
};

class GraphBuilder
{
 public:
  GraphBuilder(sta::dbSta* sta,
               est::EstimateParasitics* estimate_parasitics,
               utl::Logger* logger);
  TimingGraph build();

 private:
  class EndVisitor;

  struct Driver
  {
    sta::Vertex* vertex = nullptr;
    std::vector<sta::Vertex*> loads;
    std::vector<sta::Edge*> edges;
    int level = 0;
  };

  struct RawArc
  {
    sta::Vertex* from;
    const sta::TimingArc* arc;
    uint16_t slew_aps;
    uint16_t arrival_aps;
  };

  struct RawEnd
  {
    TimingEnd end;
    PathClass path_class;
    float slack;
    // Check arc whose margin was removed from required.
    const sta::TimingArc* check_arc;
    float margin;
  };

  template <class Func>
  void forEachAp(Func&& func) const;
  // Analysis points of the modes that satisfy pred.
  template <class Pred>
  uint16_t modeAps(Pred&& pred) const;

  void findDrivers();
  void levelizeDrivers();
  void numberPins();
  bool isFixed(sta::Vertex* vertex) const;
  int sourcePin(sta::Vertex* vertex);

  void addArcs();
  std::vector<RawArc> findArcs(const Driver& driver) const;
  uint16_t slewAps(sta::Edge* edge) const;
  uint16_t arrivalAps(sta::Edge* edge) const;
  int thresholdLibrary(const sta::Pin* pin);
  void addThresholds();

  void addRcTree(const Driver& driver);
  float pinCap(const sta::Pin* pin,
               const sta::Scene* scene,
               const sta::MinMax* min_max,
               const sta::RiseFall* rf) const;
  void addPinCaps();

  void addEnds();
  void addEnd(sta::PathEnd* path_end, std::vector<RawEnd>& ends) const;
  int checkTable(const sta::TimingArc* arc,
                 const sta::Scene* scene,
                 const sta::MinMax* min_max);
  int pathClass(const sta::Mode* mode, const PathClass& path_class);
  void addSources();
  void addLinks();

  sta::dbSta* sta_;
  est::EstimateParasitics* estimate_parasitics_;
  utl::Logger* logger_;
  sta::dbNetwork* network_;
  sta::Graph* graph_;
  sta::SearchPred1 search_pred_;
  int threads_;
  sta::SceneSeq scenes_;

  TimingGraph g_;
  ModelTables tables_;
  std::vector<Driver> drivers_;
  std::unordered_map<const sta::Vertex*, int> vertex_pins_;
  std::vector<sta::Vertex*> sources_;
  std::map<const sta::Mode*, std::vector<PathClass>> path_classes_;
  RcTreeBuilder rc_trees_;
  std::unordered_map<const sta::LibertyLibrary*, int> library_ids_;
  int skipped_latches_ = 0;
  int skipped_ends_ = 0;
};

GraphBuilder::GraphBuilder(sta::dbSta* sta,
                           est::EstimateParasitics* estimate_parasitics,
                           utl::Logger* logger)
    : sta_(sta),
      estimate_parasitics_(estimate_parasitics),
      logger_(logger),
      network_(sta->getDbNetwork()),
      graph_(sta->ensureGraph()),
      search_pred_(sta),
      threads_(std::max<int>(sta->threadCount(), 1)),
      scenes_(sta->scenes()),
      tables_(g_, scenes_),
      rc_trees_(estimate_parasitics, scenes_)
{
}

template <class Func>
void GraphBuilder::forEachAp(Func&& func) const
{
  for (const sta::Scene* scene : scenes_) {
    for (const sta::MinMax* min_max : sta::MinMax::range()) {
      func(static_cast<int>(scene->dcalcAnalysisPtIndex(min_max)),
           scene,
           min_max);
    }
  }
}

template <class Pred>
uint16_t GraphBuilder::modeAps(Pred&& pred) const
{
  uint16_t aps = 0;
  const sta::Mode* mode = nullptr;
  bool enabled = false;
  for (const sta::Scene* scene : scenes_) {
    if (scene->mode() != mode) {
      mode = scene->mode();
      enabled = pred(mode);
    }
    if (enabled) {
      aps |= 1 << scene->dcalcAnalysisPtIndex(sta::MinMax::min());
      aps |= 1 << scene->dcalcAnalysisPtIndex(sta::MinMax::max());
    }
  }
  return aps;
}

TimingGraph GraphBuilder::build()
{
  g_.num_scenes = scenes_.size();
  g_.num_aps = 2 * g_.num_scenes;
  if (g_.num_aps > 16) {
    logger_->error(utl::OPT, 7, "The sizing timer supports up to 8 scenes.");
  }

  findDrivers();
  levelizeDrivers();
  numberPins();

  addArcs();
  g_.node_begin.push_back(0);
  for (const Driver& driver : drivers_) {
    addRcTree(driver);
    g_.node_begin.push_back(g_.nodes.parent.size());
  }
  addPinCaps();
  addThresholds();
  addEnds();
  addSources();
  addLinks();

  if (skipped_latches_ > 0) {
    logger_->warn(utl::OPT,
                  9,
                  "The sizing timer ignores {} latch D to Q arcs.",
                  skipped_latches_);
  }
  if (tables_.skipped() > 0) {
    logger_->warn(utl::OPT,
                  10,
                  "The sizing timer ignores {} unsupported liberty tables.",
                  tables_.skipped());
  }
  if (skipped_ends_ > 0) {
    logger_->warn(utl::OPT,
                  11,
                  "The sizing timer ignores {} endpoints in the clock network.",
                  skipped_ends_);
  }
  return std::move(g_);
}

bool GraphBuilder::isFixed(sta::Vertex* vertex) const
{
  return std::ranges::any_of(sta_->modes(), [&](const sta::Mode* mode) {
    return mode->clkNetwork()->isClock(vertex);
  });
}

void GraphBuilder::findDrivers()
{
  sta::VertexIterator vertex_iter(graph_);
  while (vertex_iter.hasNext()) {
    sta::Vertex* vertex = vertex_iter.next();
    if (!vertex->isDriver(network_) || isFixed(vertex)) {
      continue;
    }
    Driver driver;
    driver.vertex = vertex;
    bool drives_output = false;
    sta::VertexOutEdgeIterator out_iter(vertex, graph_);
    while (out_iter.hasNext()) {
      sta::Edge* edge = out_iter.next();
      if (edge->isWire()) {
        driver.loads.push_back(edge->to(graph_));
      } else if (!edge->role()->isTimingCheck()) {
        drives_output = true;
      }
    }
    // Arcs can start at an output, e.g. CON to SN of an adder. The driver is
    // then also its own load.
    if (drives_output) {
      driver.loads.push_back(vertex);
    }
    if (driver.loads.empty()) {
      continue;
    }
    sta::VertexInEdgeIterator in_iter(vertex, graph_);
    while (in_iter.hasNext()) {
      sta::Edge* edge = in_iter.next();
      if (edge->role()->isLatchDtoQ()) {
        skipped_latches_++;
      } else if (!edge->isWire() && slewAps(edge) != 0) {
        driver.edges.push_back(edge);
      }
    }
    // Edge order depends on the netlist edit history.
    std::ranges::sort(driver.loads, {}, [&](const sta::Vertex* load) {
      return graph_->id(load);
    });
    drivers_.push_back(std::move(driver));
  }
}

void GraphBuilder::levelizeDrivers()
{
  std::ranges::stable_sort(
      drivers_, {}, [](const Driver& d) { return d.vertex->level(); });
  // STA levels count pins and the clock network, so renumber by driver.
  std::unordered_map<const sta::Vertex*, int> load_levels;
  for (Driver& driver : drivers_) {
    for (const sta::Edge* edge : driver.edges) {
      const auto it = load_levels.find(edge->from(graph_));
      if (it != load_levels.end()) {
        driver.level = std::max(driver.level, it->second + 1);
      }
    }
    for (const sta::Vertex* load : driver.loads) {
      load_levels[load] = driver.level;
    }
  }
  std::ranges::stable_sort(drivers_, {}, &Driver::level);
  g_.level_begin.push_back(0);
  for (int i = 1; i < static_cast<int>(drivers_.size()); i++) {
    if (drivers_[i].level != drivers_[i - 1].level) {
      g_.level_begin.push_back(i);
    }
  }
  g_.level_begin.push_back(drivers_.size());
}

void GraphBuilder::numberPins()
{
  g_.num_drivers = drivers_.size();
  g_.load_begin.push_back(0);
  for (const Driver& driver : drivers_) {
    for (sta::Vertex* load : driver.loads) {
      vertex_pins_[load] = g_.num_loads++;
      g_.load_driver.push_back(g_.driver_vertices.size());
      g_.pin_vertices.push_back(load);
    }
    g_.load_begin.push_back(g_.num_loads);
    g_.driver_vertices.push_back(driver.vertex);
  }
}

int GraphBuilder::sourcePin(sta::Vertex* vertex)
{
  const auto [it, inserted] = vertex_pins_.try_emplace(
      vertex, g_.num_loads + static_cast<int>(sources_.size()));
  if (inserted) {
    sources_.push_back(vertex);
    g_.pin_vertices.push_back(vertex);
  }
  return it->second;
}

////////////////////////////////////////////////////////////////

// Analysis points where the delay calculator uses the edge (DcalcPred).
uint16_t GraphBuilder::slewAps(sta::Edge* edge) const
{
  const sta::TimingRole* role = edge->role();
  if (role->isTimingCheck() || edge->isDisabledLoop()
      || (role == sta::TimingRole::regSetClr()
          && !sta_->variables()->presetClrArcsEnabled())
      || sta_->isDisabledBidirectInstPath(edge)) {
    return 0;
  }
  const sta::Pin* from = edge->from(graph_)->pin();
  return modeAps([&](const sta::Mode* mode) {
    const sta::Sdc* sdc = mode->sdc();
    return !sdc->isDisabledConstraint(from) && !sta_->isConstant(from, mode)
           && !sdc->isDisabledConstraint(edge)
           && !sdc->isDisabledCondDefault(edge);
  });
}

uint16_t GraphBuilder::arrivalAps(sta::Edge* edge) const
{
  return modeAps([&](const sta::Mode* mode) {
    return search_pred_.searchFrom(edge->from(graph_), mode)
           && search_pred_.searchThru(edge, mode)
           && search_pred_.searchTo(edge->to(graph_), mode);
  });
}

std::vector<GraphBuilder::RawArc> GraphBuilder::findArcs(
    const Driver& driver) const
{
  // Exceptions remove these paths before they reach the output.
  uint16_t start_aps[2] = {0, 0};
  sta::VertexPathIterator path_iter(driver.vertex, sta_);
  while (path_iter.hasNext()) {
    const sta::Path* path = path_iter.next();
    start_aps[path->rfIndex(sta_)] |= 1 << path->dcalcAnalysisPtIndex(sta_);
  }

  std::vector<RawArc> arcs;
  for (sta::Edge* edge : driver.edges) {
    sta::Vertex* from = edge->from(graph_);
    const bool is_start = !vertex_pins_.contains(from);
    const uint16_t slew_aps = slewAps(edge);
    const uint16_t edge_aps = arrivalAps(edge);
    for (const sta::TimingArc* arc : edge->timingArcSet()->arcs()) {
      const sta::RiseFall* to_rf = arc->toEdge()->asRiseFall();
      if (arc->fromEdge()->asRiseFall() == nullptr || to_rf == nullptr) {
        continue;
      }
      uint16_t arrival_aps = edge_aps & modeAps([&](const sta::Mode* mode) {
                               return sta::searchThru(edge, arc, mode);
                             });
      if (is_start) {
        arrival_aps &= start_aps[to_rf->index()];
      }
      arcs.push_back({from, arc, slew_aps, arrival_aps});
    }
  }
  return arcs;
}

void GraphBuilder::addArcs()
{
  std::vector<std::vector<RawArc>> raw_arcs(drivers_.size());
#pragma omp parallel for schedule(dynamic, 64) num_threads(threads_)
  for (size_t i = 0; i < drivers_.size(); i++) {
    if (!network_->isTopLevelPort(drivers_[i].vertex->pin())) {
      raw_arcs[i] = findArcs(drivers_[i]);
    }
  }

  g_.arc_begin.push_back(0);
  for (size_t i = 0; i < drivers_.size(); i++) {
    sta::Vertex* vertex = drivers_[i].vertex;
    g_.port_pin.push_back(
        network_->isTopLevelPort(vertex->pin()) ? sourcePin(vertex) : -1);
    for (const RawArc& raw : raw_arcs[i]) {
      const sta::RiseFall* from_rf = raw.arc->fromEdge()->asRiseFall();
      const sta::RiseFall* to_rf = raw.arc->toEdge()->asRiseFall();
      g_.arcs.push_back({.from_pin = sourcePin(raw.from),
                         .model = tables_.gateModels(raw.arc),
                         .from_rf = static_cast<uint8_t>(from_rf->index()),
                         .to_rf = static_cast<uint8_t>(to_rf->index()),
                         .slew_aps = raw.slew_aps,
                         .arrival_aps = raw.arrival_aps});
      g_.sta_arcs.push_back(raw.arc);
    }
    g_.arc_begin.push_back(g_.arcs.size());
  }
}

// Libraries with the same thresholds share an index.
int GraphBuilder::thresholdLibrary(const sta::Pin* pin)
{
  const sta::LibertyPort* port = network_->libertyPort(pin);
  const sta::LibertyLibrary* library
      = port && !network_->isTopLevelPort(pin)
            ? port->libertyCell()->libertyLibrary()
            : network_->defaultLibertyLibrary();
  const auto [it, inserted] = library_ids_.try_emplace(library, 0);
  if (!inserted) {
    return it->second;
  }
  std::array<WaveThresholds, 2> thresholds;
  for (const sta::RiseFall* rf : sta::RiseFall::range()) {
    thresholds[rf->index()] = {.vth = library->outputThreshold(rf),
                               .input_vth = library->inputThreshold(rf),
                               .vl = library->slewLowerThreshold(rf),
                               .vh = library->slewUpperThreshold(rf),
                               .slew_derate = library->slewDerateFromLibrary()};
  }
  const int count = g_.thresholds.size() / 2;
  int id = 0;
  while (id < count
         && !std::equal(thresholds.begin(),
                        thresholds.end(),
                        g_.thresholds.begin() + 2 * id)) {
    id++;
  }
  if (id == count) {
    g_.thresholds.insert(
        g_.thresholds.end(), thresholds.begin(), thresholds.end());
  }
  it->second = id;
  return id;
}

void GraphBuilder::addThresholds()
{
  for (const Driver& driver : drivers_) {
    g_.driver_library.push_back(thresholdLibrary(driver.vertex->pin()));
    for (const sta::Vertex* load : driver.loads) {
      g_.pin_library.push_back(thresholdLibrary(load->pin()));
    }
  }
}

////////////////////////////////////////////////////////////////

void GraphBuilder::addRcTree(const Driver& driver)
{
  const size_t first_load_node = g_.load_node.size();
  g_.load_node.resize(first_load_node + driver.loads.size(), 0);
  const sta::Pin* drvr_pin = driver.vertex->pin();
  const sta::Scene* scene0 = scenes_.front();
  if (scene0->parasitics(sta::MinMax::max())
          ->findPiElmore(drvr_pin, sta::RiseFall::rise(), sta::MinMax::max())
      == nullptr) {
    return;
  }
  const std::unique_ptr<est::SteinerTree> tree(
      estimate_parasitics_->makeSteinerTree(drvr_pin));
  if (tree == nullptr) {
    return;
  }
  std::vector<odb::Point> locs;
  std::vector<int> loads;
  for (size_t i = 0; i < driver.loads.size(); i++) {
    if (driver.loads[i] != driver.vertex) {
      locs.push_back(network_->location(driver.loads[i]->pin()));
      loads.push_back(i);
    }
  }
  std::vector<int> nodes;
  if (rc_trees_.add(
          *tree, network_->location(drvr_pin), locs, g_.nodes, nodes)) {
    for (size_t i = 0; i < loads.size(); i++) {
      g_.load_node[first_load_node + loads[i]] = nodes[i];
    }
  }
}

float GraphBuilder::pinCap(const sta::Pin* pin,
                           const sta::Scene* scene,
                           const sta::MinMax* min_max,
                           const sta::RiseFall* rf) const
{
  if (network_->libertyPort(pin) != nullptr) {
    return scene->sdc()->pinCapacitance(pin, rf, scene, min_max);
  }
  if (network_->isTopLevelPort(pin)) {
    return scene->sdc()->portExtCap(network_->port(pin), rf, min_max);
  }
  return 0.0f;
}

void GraphBuilder::addPinCaps()
{
  const int values = g_.valuesPerPin();
  auto add_caps = [&](std::vector<float>& caps,
                      const std::vector<sta::Vertex*>& vertices,
                      int count,
                      bool drivers) {
    caps.resize(static_cast<size_t>(count) * values);
#pragma omp parallel for schedule(static) num_threads(threads_)
    for (int i = 0; i < count; i++) {
      const sta::Pin* pin = vertices[i]->pin();
      if (!drivers && vertices[i] == g_.driver_vertices[g_.load_driver[i]]) {
        continue;
      }
      forEachAp(
          [&](int ap, const sta::Scene* scene, const sta::MinMax* min_max) {
            for (const sta::RiseFall* rf : sta::RiseFall::range()) {
              caps[static_cast<size_t>(i) * values + 2 * ap + rf->index()]
                  = pinCap(pin, scene, min_max, rf);
            }
          });
    }
  };
  add_caps(g_.driver_cap, g_.driver_vertices, g_.num_drivers, true);
  add_caps(g_.pin_cap, g_.pin_vertices, g_.num_loads, false);
}

////////////////////////////////////////////////////////////////

// Collect the worst end per transition, analysis point and path class.
class GraphBuilder::EndVisitor : public sta::PathEndVisitor
{
 public:
  explicit EndVisitor(const GraphBuilder* builder) : builder_(builder) {}
  sta::PathEndVisitor* copy() const override { return new EndVisitor(*this); }
  void visit(sta::PathEnd* path_end) override
  {
    if (!path_end->isUnconstrained()) {
      builder_->addEnd(path_end, ends_);
    }
  }
  std::vector<RawEnd>& ends() { return ends_; }

 private:
  const GraphBuilder* builder_;
  std::vector<RawEnd> ends_;
};

int GraphBuilder::pathClass(const sta::Mode* mode, const PathClass& path_class)
{
  std::vector<PathClass>& classes = path_classes_[mode];
  const auto it = std::ranges::find(classes, path_class);
  const int index = it - classes.begin();
  if (it == classes.end()) {
    classes.push_back(path_class);
    g_.num_classes = std::max(g_.num_classes, index + 1);
  }
  return index;
}

int GraphBuilder::checkTable(const sta::TimingArc* arc,
                             const sta::Scene* scene,
                             const sta::MinMax* min_max)
{
  const auto* check = dynamic_cast<const sta::CheckTableModel*>(
      arc->checkModel(scene, min_max));
  if (check == nullptr || check->checkModel() == nullptr) {
    return -1;
  }
  return tables_.addTable(check->checkModel(),
                          arc->from()->libertyCell(),
                          scene->sdc()->operatingConditions(min_max));
}

void GraphBuilder::addEnd(sta::PathEnd* path_end,
                          std::vector<RawEnd>& ends) const
{
  const sta::Path* path = path_end->path();
  const sta::Scene* scene = path->scene(sta_);
  const sta::MinMax* min_max = path->minMax(sta_);
  const uint8_t rf = path->rfIndex(sta_);
  const uint8_t ap = path->dcalcAnalysisPtIndex(sta_);
  // Latch checks do not test for a missing path delay.
  const bool ignores_latency
      = path_end->pathDelay() != nullptr && path_end->ignoreClkLatency(sta_);
  const PathClass path_class{path->clkEdge(sta_), ignores_latency};
  const float slack = sta::delayAsFloat(path_end->slack(sta_));

  auto it = std::ranges::find_if(ends, [&](const RawEnd& raw) {
    return raw.end.ap == ap && raw.end.rf == rf && raw.path_class == path_class;
  });
  if (it == ends.end()) {
    it = ends.insert(it, RawEnd{});
  } else if (it->slack <= slack) {
    return;
  }

  RawEnd raw{};
  raw.path_class = path_class;
  raw.slack = slack;
  raw.end.check = -1;
  raw.end.rf = rf;
  raw.end.ap = ap;
  raw.end.required = sta::delayAsFloat(path_end->requiredTime(sta_));
  if (path_class.ignores_latency) {
    raw.end.required
        -= sta::delayAsFloat(sta_->search()->pathClkPathArrival(path));
  }
  const sta::TimingArc* arc = path_end->checkArc();
  if (arc != nullptr && !path_end->isLatchCheck()) {
    sta::VertexInEdgeIterator edge_iter(path->vertex(sta_), graph_);
    while (edge_iter.hasNext()) {
      const sta::Edge* edge = edge_iter.next();
      if (edge->timingArcSet() != arc->set()) {
        continue;
      }
      const sta::Vertex* clk = edge->from(graph_);
      const sta::RiseFall* clk_rf = arc->fromEdge()->asRiseFall();
      const sta::ClkNetwork* clk_network = scene->mode()->clkNetwork();
      raw.end.clk_slew
          = clk_network->isIdealClock(clk)
                ? clk_network->idealClkSlew(
                      clk->pin(), clk_rf, scene->checkClkSlewMinMax(min_max))
                : sta::delayAsFloat(graph_->slew(
                      clk, clk_rf, scene->checkClkSlewIndex(min_max)));
      raw.check_arc = arc;
      raw.margin = sta::delayAsFloat(path_end->margin(sta_));
      if (min_max == sta::MinMax::min()) {
        raw.margin = -raw.margin;
      }
      break;
    }
  }
  *it = raw;
}

void GraphBuilder::addEnds()
{
  std::vector<sta::Vertex*> endpoints(sta_->endpoints().begin(),
                                      sta_->endpoints().end());
  std::ranges::sort(
      endpoints, {}, [&](const sta::Vertex* v) { return graph_->id(v); });
  std::vector<std::vector<RawEnd>> raw_ends(endpoints.size());
#pragma omp parallel num_threads(threads_)
  {
    sta::VisitPathEnds visit_ends(sta_);
#pragma omp for schedule(dynamic, 16)
    for (size_t i = 0; i < endpoints.size(); i++) {
      EndVisitor visitor(this);
      visit_ends.visitPathEnds(endpoints[i], &visitor);
      raw_ends[i] = std::move(visitor.ends());
    }
  }

  for (size_t i = 0; i < endpoints.size(); i++) {
    if (raw_ends[i].empty()) {
      continue;
    }
    const auto pin = vertex_pins_.find(endpoints[i]);
    if (pin == vertex_pins_.end() || pin->second >= g_.num_loads) {
      skipped_ends_++;
      continue;
    }
    for (const RawEnd& raw : raw_ends[i]) {
      const sta::Scene* scene = scenes_[TimingGraph::scene(raw.end.ap)];
      TimingEnd end = raw.end;
      end.pin = pin->second;
      end.endpoint = g_.endpoint_vertices.size();
      end.path_class = pathClass(scene->mode(), raw.path_class);
      if (raw.check_arc != nullptr) {
        end.check = checkTable(raw.check_arc,
                               scene,
                               TimingGraph::isMax(end.ap) ? sta::MinMax::max()
                                                          : sta::MinMax::min());
        if (end.check >= 0) {
          end.required += raw.margin;
        }
      }
      g_.ends.push_back(end);
      g_.end_sta_slack.push_back(raw.slack);
    }
    g_.endpoint_vertices.push_back(endpoints[i]);
  }
  g_.num_endpoints = g_.endpoint_vertices.size();
}

// Slews and arrivals of clock pins and input ports.
void GraphBuilder::addSources()
{
  const int values = g_.valuesPerPin();
  const int classes = g_.num_classes;
  g_.num_pins = g_.num_loads + sources_.size();
  g_.source_slew.resize(sources_.size() * values);
  g_.source_arrival.resize(sources_.size() * values * classes);
  for (size_t i = 0; i < sources_.size(); i++) {
    sta::Vertex* vertex = sources_[i];
    float* arrivals = &g_.source_arrival[i * values * classes];
    for (int k = 0; k < values; k++) {
      g_.source_slew[i * values + k] = sta::delayAsFloat(
          graph_->slew(vertex, sta::RiseFall::find(k & 1), k >> 1));
      std::fill_n(arrivals + k * classes,
                  classes,
                  initValue(TimingGraph::isMax(k >> 1)));
    }
    sta::VertexPathIterator path_iter(vertex, sta_);
    while (path_iter.hasNext()) {
      const sta::Path* path = path_iter.next();
      const int ap = path->dcalcAnalysisPtIndex(sta_);
      const int k = 2 * ap + path->rfIndex(sta_);
      const std::vector<PathClass>& path_classes
          = path_classes_[path->mode(sta_)];
      for (size_t c = 0; c < path_classes.size(); c++) {
        if (path_classes[c].clk_edge != path->clkEdge(sta_)) {
          continue;
        }
        float arrival = sta::delayAsFloat(path->arrival());
        if (path_classes[c].ignores_latency) {
          arrival
              -= sta::delayAsFloat(sta_->search()->pathClkPathArrival(path));
        }
        float& value = arrivals[k * classes + c];
        value = merge(TimingGraph::isMax(ap), arrival, value);
      }
    }
  }
}

void GraphBuilder::addLinks()
{
  g_.arc_driver.resize(g_.arcs.size());
  for (int i = 0; i < g_.num_drivers; i++) {
    std::fill(g_.arc_driver.begin() + g_.arc_begin[i],
              g_.arc_driver.begin() + g_.arc_begin[i + 1],
              i);
  }

  g_.wire_begin.push_back(0);
  for (int load = 0; load < g_.num_loads; load++) {
    const int driver = g_.load_driver[load];
    for (int a = g_.arc_begin[driver]; a < g_.arc_begin[driver + 1]; a++) {
      g_.wires.push_back({load, a});
    }
    g_.wire_begin.push_back(g_.wires.size());
  }

  linkFanouts(g_);

  g_.end_begin.assign(g_.num_endpoints + 1, 0);
  for (const TimingEnd& end : g_.ends) {
    g_.end_begin[end.endpoint + 1]++;
  }
  std::partial_sum(
      g_.end_begin.begin(), g_.end_begin.end(), g_.end_begin.begin());
}

}  // namespace

void linkFanouts(TimingGraph& g)
{
  g.fanout_begin.assign(g.num_pins + 1, 0);
  for (const TimingArcData& arc : g.arcs) {
    g.fanout_begin[arc.from_pin + 1]++;
  }
  std::partial_sum(
      g.fanout_begin.begin(), g.fanout_begin.end(), g.fanout_begin.begin());
  std::vector<int> next = g.fanout_begin;
  g.fanout_arcs.resize(g.arcs.size());
  for (size_t i = 0; i < g.arcs.size(); i++) {
    g.fanout_arcs[next[g.arcs[i].from_pin]++] = i;
  }
}

TimingGraph makeTimingGraph(sta::dbSta* sta,
                            est::EstimateParasitics* estimate_parasitics,
                            utl::Logger* logger)
{
  if (estimate_parasitics->isIncrementalParasiticsEnabled()) {
    estimate_parasitics->updateParasitics();
  }
  sta->updateTiming(false);
  return GraphBuilder(sta, estimate_parasitics, logger).build();
}

}  // namespace opt
