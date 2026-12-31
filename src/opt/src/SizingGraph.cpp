// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include "SizingGraph.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <unordered_map>
#include <utility>
#include <vector>

#include "CellLibrary.h"
#include "DrvChecker.h"
#include "ModelTables.h"
#include "TimerKernels.h"
#include "TimingGraph.h"
#include "db_sta/dbNetwork.hh"
#include "db_sta/dbSta.hh"
#include "odb/db.h"
#include "sta/ClkNetwork.hh"
#include "sta/Delay.hh"
#include "sta/FuncExpr.hh"
#include "sta/Graph.hh"
#include "sta/InternalPower.hh"
#include "sta/LeakagePower.hh"
#include "sta/Liberty.hh"
#include "sta/MinMax.hh"
#include "sta/Mode.hh"
#include "sta/PortDirection.hh"
#include "sta/PowerClass.hh"
#include "sta/Scene.hh"
#include "sta/Sdc.hh"
#include "sta/TableModel.hh"
#include "sta/TimingArc.hh"
#include "sta/Transition.hh"

namespace opt {

namespace {

using PortSeq = std::vector<const sta::LibertyPort*>;

bool evaluate(const sta::FuncExpr* expr, const PortSeq& inputs, uint32_t values)
{
  using Op = sta::FuncExpr::Op;
  switch (expr->op()) {
    case Op::port: {
      const auto it = std::ranges::find(inputs, expr->port());
      if (it != inputs.end()) {
        return values >> (it - inputs.begin()) & 1;
      }
      const sta::FuncExpr* function = expr->port()->function();
      return function != nullptr && evaluate(function, inputs, values);
    }
    case Op::not_:
      return !evaluate(expr->left(), inputs, values);
    case Op::or_:
      return evaluate(expr->left(), inputs, values)
             || evaluate(expr->right(), inputs, values);
    case Op::and_:
      return evaluate(expr->left(), inputs, values)
             && evaluate(expr->right(), inputs, values);
    case Op::xor_:
      return evaluate(expr->left(), inputs, values)
             != evaluate(expr->right(), inputs, values);
    case Op::one:
      return true;
    case Op::zero:
      return false;
  }
  return false;
}

class SizingBuilder
{
 public:
  SizingBuilder(sta::dbSta* sta,
                CellLibrary& library,
                TimingGraph& graph,
                PowerData& power,
                const SizingMoves& moves)
      : sta_(sta),
        library_(library),
        g_(graph),
        power_(power),
        options_(moves),
        network_(sta->getDbNetwork()),
        scenes_(sta->scenes()),
        tables_(graph, scenes_),
        threads_(std::max<int>(sta->threadCount(), 1))
  {
  }
  SizingGraph build();

 private:
  struct Family
  {
    PortSeq inputs;  // of the first cell
    PortSeq outputs;
    std::vector<const sta::LibertyCell*> cells;
    std::unordered_map<const sta::TimingArc*, int> arc_slots;
    int usable = 0;  // the first cells
  };

  bool isSizable(odb::dbInst* inst, const sta::LibertyCell* cell) const;
  void addSpares();
  void addSpareDrivers(sta::LibertyCell* cell, int count);
  void addSpareInstances(sta::LibertyCell* cell, int count);
  void addGateChoices();
  void addHoldChoices();
  void addInstances();
  int findFamily(sta::LibertyCell* cell);
  bool addCell(int family, sta::LibertyCell* cell);
  void addSwapPairs(int family);
  void addLimits();
  void loadPower();
  void addPower();
  void addEditable();
  void addMoves();
  bool canSwap(int inst, const SwapPair& pair) const;

  sta::dbSta* sta_;
  CellLibrary& library_;
  TimingGraph& g_;
  PowerData& power_;
  SizingMoves options_;
  sta::dbNetwork* network_;
  sta::SceneSeq scenes_;
  ModelTables tables_;
  int threads_;
  SizingGraph s_;

  std::vector<Family> families_;
  // Model, cap and limit data of a cell.
  struct CellData
  {
    std::vector<int> models;
    std::vector<float> caps;
    std::vector<int> energy;
    std::vector<float> max_caps;
    std::vector<float> leakage;
    float width;
    sta::LibertyCell* cell;
  };
  std::vector<std::vector<CellData>> family_cells_;
  std::unordered_map<const sta::LibertyCell*, std::pair<int, int>> cell_ids_;
  std::unordered_map<const sta::LibertyCell*, int> family_ids_;
  std::vector<const sta::Instance*> sta_insts_;
  int site_width_ = 1;
};

SizingGraph SizingBuilder::build()
{
  odb::dbBlock* block = network_->block();
  for (odb::dbRow* row : block->getRows()) {
    site_width_ = std::max<int>(row->getSpacing(), 1);
    break;
  }
  if (options_.buffer) {
    addSpares();
  }
  if (options_.buffer || options_.shift) {
    g_.node_capacity = 2 * g_.nodes.parent.size() + 1000000;
    g_.wire_capacity = 3 * g_.wires.size() / 2 + 1000000;
    g_.load_id_capacity = 3 * static_cast<size_t>(g_.num_loads) + 1000000;
  }
  addInstances();
  if (g_.num_spares > 0) {
    addSpareInstances(library_.buffers().front(), s_.num_spare_buffers);
    addSpareInstances(library_.inverters().front(), s_.num_spare_inverters);
    addGateChoices();
  }

  for (size_t f = 0; f < families_.size(); f++) {
    const Family& family = families_[f];
    CellFamily& out = s_.families[f];
    out.num_cells = family_cells_[f].size();
    out.num_slots
        = family.arc_slots.empty() ? 0 : family_cells_[f].front().models.size();
    out.num_inputs = family.inputs.size();
    out.num_outputs = family.outputs.size();
    out.cell_begin = s_.cells.size();
    out.model_begin = s_.slot_models.size();
    out.cap_begin = s_.input_caps.size() / g_.valuesPerPin();
    out.out_begin = s_.energy_tables.size() / g_.num_scenes;
    for (const CellData& cell : family_cells_[f]) {
      auto append = [](auto& to, const auto& from) {
        to.insert(to.end(), from.begin(), from.end());
      };
      append(s_.slot_models, cell.models);
      append(s_.input_caps, cell.caps);
      append(s_.energy_tables, cell.energy);
      append(s_.max_caps, cell.max_caps);
      append(s_.cell_leakage, cell.leakage);
      s_.cell_width.push_back(cell.width);
      s_.cells.push_back(cell.cell);
    }
  }
  s_.num_insts = s_.insts.size();
  addEditable();
  addLimits();
  addPower();
  addMoves();
  return std::move(s_);
}

bool SizingBuilder::isSizable(odb::dbInst* inst,
                              const sta::LibertyCell* cell) const
{
  if (inst == nullptr || inst->isDoNotTouch() || inst->isFixed()
      || cell->isMacro() || cell->isSequential() || cell->isClockGate()) {
    return false;
  }
  for (odb::dbITerm* iterm : inst->getITerms()) {
    const odb::dbNet* net = iterm->getNet();
    if (net != nullptr && net->getSigType() == odb::dbSigType::CLOCK) {
      return false;
    }
  }
  return true;
}

void SizingBuilder::addSpares()
{
  if (library_.buffers().empty() || library_.inverters().empty()) {
    return;
  }
  const int num_drivers = g_.num_drivers;
  // Hold fixing needs up to about one gate per endpoint.
  s_.num_spare_buffers
      = std::clamp(num_drivers / 5 + g_.num_endpoints, 2000, 150000);
  s_.num_spare_inverters = std::clamp(num_drivers / 10, 2000, 100000);
  g_.num_spares = s_.num_spare_buffers + s_.num_spare_inverters;
  for (TimingArcData& arc : g_.arcs) {
    if (arc.from_pin >= g_.num_loads) {
      arc.from_pin += g_.num_spares;
    }
  }
  for (int& pin : g_.port_pin) {
    if (pin >= 0) {
      pin += g_.num_spares;
    }
  }
  g_.pin_vertices.insert(
      g_.pin_vertices.begin() + g_.num_loads, g_.num_spares, nullptr);
  addSpareDrivers(library_.buffers().front(), s_.num_spare_buffers);
  addSpareDrivers(library_.inverters().front(), s_.num_spare_inverters);
  g_.num_pins += g_.num_spares;
  linkFanouts(g_);
}

void SizingBuilder::addSpareDrivers(sta::LibertyCell* cell, int count)
{
  const uint16_t aps = (1 << g_.num_aps) - 1;
  // Assume all cells of the library use the same thresholds.
  int library = 0;
  for (int i = 0; i < g_.numNetlistDrivers(); i++) {
    if (i < static_cast<int>(g_.driver_vertices.size())
        && g_.driver_vertices[i] != nullptr
        && !network_->isTopLevelPort(g_.driver_vertices[i]->pin())) {
      library = g_.driver_library[i];
      break;
    }
  }
  for (int i = 0; i < count; i++) {
    const int driver = g_.num_drivers++;
    const int load = g_.num_loads++;
    for (const sta::TimingArcSet* set : cell->timingArcSets()) {
      for (const sta::TimingArc* arc : set->arcs()) {
        g_.arcs.push_back({.from_pin = load,
                           .model = tables_.gateModels(arc),
                           .from_rf = static_cast<uint8_t>(
                               arc->fromEdge()->asRiseFall()->index()),
                           .to_rf = static_cast<uint8_t>(
                               arc->toEdge()->asRiseFall()->index()),
                           .slew_aps = aps,
                           .arrival_aps = aps});
        g_.sta_arcs.push_back(arc);
        g_.arc_driver.push_back(driver);
      }
    }
    g_.arc_begin.push_back(g_.arcs.size());
    g_.load_begin.push_back(g_.load_begin.back());
    g_.node_begin.push_back(g_.node_begin.back());
    g_.wire_begin.push_back(g_.wire_begin.back());
    g_.load_driver.push_back(-1);
    g_.load_node.push_back(0);
    g_.port_pin.push_back(-1);
    g_.driver_library.push_back(library);
    g_.pin_library.push_back(library);
    g_.driver_vertices.push_back(nullptr);
    g_.driver_cap.resize(g_.driver_cap.size() + g_.valuesPerPin());
    g_.pin_cap.resize(g_.pin_cap.size() + g_.valuesPerPin());
  }
}

void SizingBuilder::addSpareInstances(sta::LibertyCell* cell, int count)
{
  const int family_id = findFamily(cell);
  const Family& family = families_[family_id];
  const int first = s_.driver_inst.size();
  const int first_load = s_.load_inst.size();
  for (int i = 0; i < count; i++) {
    const int inst = s_.insts.size();
    const int driver = first + i;
    s_.insts.push_back(nullptr);
    s_.inst_family.push_back(family_id);
    s_.inst_cell.push_back(cell_ids_[cell].second);
    s_.inst_kind.push_back(cell->isBuffer() ? GateKind::kBuffer
                                            : GateKind::kInverter);
    s_.inst_drivers.push_back(driver);
    s_.inst_driver_begin.push_back(s_.inst_drivers.size());
    s_.inst_loads.push_back(first_load + i);
    s_.inst_load_begin.push_back(s_.inst_loads.size());
    s_.driver_inst.push_back(inst);
    s_.load_inst.push_back(inst);
    for (int a = g_.arc_begin[driver]; a < g_.arc_begin[driver + 1]; a++) {
      s_.arc_slots.push_back(family.arc_slots.at(g_.sta_arcs[a]));
    }
  }
}

// Initial cells for new gates. Sizing refines them later.
void SizingBuilder::addGateChoices()
{
  constexpr float kMaxArea = 5.0f;
  auto select = [](const std::vector<sta::LibertyCell*>& cells, size_t count) {
    float min_area = CellLibrary::kInf;
    for (const sta::LibertyCell* cell : cells) {
      min_area = std::min(min_area, cell->area());
    }
    auto beats = [](const sta::LibertyCell* a, const sta::LibertyCell* b) {
      return a->area() <= b->area()
             && CellLibrary::driveResistance(a)
                    <= CellLibrary::driveResistance(b)
             && CellLibrary::leakage(a) <= CellLibrary::leakage(b);
    };
    std::vector<sta::LibertyCell*> good;
    for (sta::LibertyCell* cell : cells) {
      if (cell->area() <= kMaxArea * min_area
          && std::ranges::none_of(cells, [&](const sta::LibertyCell* other) {
               return other != cell && beats(other, cell)
                      && (!beats(cell, other) || other < cell);
             })) {
        good.push_back(cell);
      }
    }
    std::ranges::sort(good, {}, CellLibrary::driveResistance);
    std::vector<sta::LibertyCell*> result;
    count = std::min(count, good.size());
    for (size_t i = 0; i < count; i++) {
      result.push_back(
          good[count > 1 ? i * (good.size() - 1) / (count - 1) : 0]);
    }
    return result;
  };
  auto width = [&](const sta::LibertyCell* cell) {
    return static_cast<int>(network_->staToDb(cell)->getWidth()) / site_width_;
  };
  for (const sta::LibertyCell* cell : select(library_.buffers(), 8)) {
    s_.gate_choices.push_back({{cell_ids_.at(cell).second, -1}});
    s_.choice_width.push_back(width(cell));
  }
  // The first inverter drives about three times its input cap.
  const std::vector<sta::LibertyCell*> inverters
      = select(library_.inverters(), 6);
  for (const sta::LibertyCell* second : inverters) {
    const sta::LibertyCell* first = nullptr;
    for (const sta::LibertyCell* cell : inverters) {
      if (first == nullptr
          || std::abs(std::log(CellLibrary::driveResistance(cell)
                               / CellLibrary::driveResistance(second) / 3.0f))
                 < std::abs(std::log(CellLibrary::driveResistance(first)
                                     / CellLibrary::driveResistance(second)
                                     / 3.0f))) {
        first = cell;
      }
    }
    s_.gate_choices.push_back(
        {{cell_ids_.at(first).second, cell_ids_.at(second).second}});
    s_.choice_width.push_back(width(first) + width(second));
  }
  s_.num_setup_choices = s_.gate_choices.size();
  addHoldChoices();
  const WaveThresholds& th
      = g_.thresholds[2 * g_.driver_library[g_.num_drivers - 1]];
  s_.slew_factor = std::log((1.0 - th.vl) / (1.0 - th.vh)) / th.slew_derate;
}

// Cells that add delay with low leakage and width.
void SizingBuilder::addHoldChoices()
{
  constexpr float kSlew = 20e-12f;
  constexpr float kLoad = 1e-15f;
  constexpr float kMaxArea = 5.0f;
  struct Choice
  {
    GateChoice gate;
    float delay;
    float leakage;
    int width;
  };
  std::vector<Choice> choices;
  for (const auto* cells : {&library_.buffers(), &library_.inverters()}) {
    const int count = cells == &library_.inverters() ? 2 : 1;
    float min_area = CellLibrary::kInf;
    for (const sta::LibertyCell* cell : *cells) {
      min_area = std::min(min_area, cell->area());
    }
    for (const sta::LibertyCell* cell : *cells) {
      if (cell->area() > kMaxArea * min_area) {
        continue;
      }
      sta::LibertyPort* in;
      sta::LibertyPort* out;
      cell->bufferPorts(in, out);
      float delay = CellLibrary::kInf;
      for (const sta::Scene* scene : scenes_) {
        float sum = 0.0f;
        float slew = kSlew;
        for (int i = count - 1; i >= 0; i--) {
          const float load = i > 0 ? library_.inputCap(in, scene) : kLoad;
          float gate_delay;
          library_.gateDelay(out, slew, load, scene, gate_delay, slew);
          sum += gate_delay;
        }
        delay = std::min(delay, sum);
      }
      const int id = cell_ids_.at(cell).second;
      const int width
          = static_cast<int>(network_->staToDb(cell)->getWidth()) / site_width_;
      choices.push_back({{{id, count == 2 ? id : -1}},
                         delay,
                         count * CellLibrary::leakage(cell),
                         count * width});
    }
  }
  auto beats = [](const Choice& a, const Choice& b) {
    return a.delay >= b.delay && a.leakage <= b.leakage && a.width <= b.width;
  };
  std::vector<Choice> good;
  for (const Choice& choice : choices) {
    if (std::ranges::none_of(choices, [&](const Choice& other) {
          return &other != &choice && beats(other, choice)
                 && (!beats(choice, other) || &other < &choice);
        })) {
      good.push_back(choice);
    }
  }
  std::ranges::sort(good, {}, &Choice::leakage);
  const size_t count = std::min<size_t>(s_.num_setup_choices, good.size());
  for (size_t i = 0; i < count; i++) {
    const Choice& choice
        = good[count > 1 ? i * (good.size() - 1) / (count - 1) : 0];
    s_.gate_choices.push_back(choice.gate);
    s_.choice_width.push_back(choice.width);
  }
}

// Nets with ports or pins outside the timing graph are not edited.
void SizingBuilder::addEditable()
{
  s_.net_editable.assign(g_.num_drivers, 1);
  s_.net_complete.assign(g_.num_drivers, 1);
  s_.load_movable.assign(g_.num_loads, 1);
  for (int i = 0; i < g_.numNetlistDrivers(); i++) {
    const sta::Pin* pin = g_.driver_vertices[i]->pin();
    odb::dbNet* net = network_->findFlatDbNet(pin);
    s_.net_complete[i] = net != nullptr && !net->isSpecial()
                         && static_cast<int>(net->getITermCount())
                                    + static_cast<int>(net->getBTermCount())
                                == g_.load_begin[i + 1] - g_.load_begin[i] + 1;
    s_.net_editable[i]
        = s_.net_complete[i] && !net->isDoNotTouch()
          && net->getSigType() == odb::dbSigType::SIGNAL
          && net->getBTermCount() <= (network_->isTopLevelPort(pin) ? 1 : 0);
  }
}

void SizingBuilder::addInstances()
{
  std::unordered_map<const sta::Instance*, int> ids;
  std::unordered_map<const sta::Vertex*, int> drivers;
  std::unordered_map<const sta::Vertex*, int> loads;
  const int num_drivers = g_.numNetlistDrivers();
  const int num_loads = g_.numNetlistLoads();
  for (int i = 0; i < num_drivers; i++) {
    drivers[g_.driver_vertices[i]] = i;
  }
  for (int i = 0; i < num_loads; i++) {
    // An output can also be its own load.
    if (g_.pin_vertices[i] != g_.driver_vertices[g_.load_driver[i]]) {
      loads[g_.pin_vertices[i]] = i;
    }
  }
  s_.driver_inst.assign(num_drivers, -1);
  s_.load_inst.assign(num_loads, -1);
  s_.arc_slots.assign(g_.arc_begin[num_drivers], -1);
  s_.inst_load_begin.push_back(0);
  s_.inst_driver_begin.push_back(0);

  sta::Graph* graph = sta_->graph();
  for (int i = 0; i < num_drivers; i++) {
    const sta::Pin* pin = g_.driver_vertices[i]->pin();
    if (network_->isTopLevelPort(pin)) {
      continue;
    }
    const sta::Instance* inst = network_->instance(pin);
    if (!ids.try_emplace(inst, -1).second) {
      continue;
    }
    sta::LibertyCell* cell = network_->libertyCell(inst);
    odb::dbInst* db_inst = network_->staToDb(inst);
    if (cell == nullptr || !isSizable(db_inst, cell)) {
      continue;
    }
    const int family_id = findFamily(cell);
    if (family_id < 0) {
      continue;
    }
    if (!cell_ids_.contains(cell) && !addCell(family_id, cell)) {
      continue;
    }
    const Family& family = families_[family_id];

    // Find all drivers first so a cell with unknown arcs stays fixed.
    std::vector<int> inst_drivers;
    bool known = true;
    for (const sta::LibertyPort* port : family.outputs) {
      const sta::Pin* out
          = network_->findPin(inst, cell->findLibertyPort(port->name()));
      const auto it
          = out ? drivers.find(graph->pinDrvrVertex(out)) : drivers.end();
      inst_drivers.push_back(it == drivers.end() ? -1 : it->second);
      if (it != drivers.end()) {
        for (int a = g_.arc_begin[it->second]; a < g_.arc_begin[it->second + 1];
             a++) {
          known &= family.arc_slots.contains(g_.sta_arcs[a]);
        }
      }
    }
    if (!known) {
      continue;
    }

    const int id = s_.insts.size();
    ids[inst] = id;
    s_.insts.push_back(db_inst);
    sta_insts_.push_back(inst);
    s_.inst_family.push_back(family_id);
    s_.inst_cell.push_back(cell_ids_[cell].second);
    s_.inst_kind.push_back(cell->isBuffer()     ? GateKind::kBuffer
                           : cell->isInverter() ? GateKind::kInverter
                                                : GateKind::kOther);
    for (const int driver : inst_drivers) {
      s_.inst_drivers.push_back(driver);
      if (driver >= 0) {
        s_.driver_inst[driver] = id;
        for (int a = g_.arc_begin[driver]; a < g_.arc_begin[driver + 1]; a++) {
          s_.arc_slots[a] = family.arc_slots.at(g_.sta_arcs[a]);
        }
      }
    }
    s_.inst_driver_begin.push_back(s_.inst_drivers.size());
    for (const sta::LibertyPort* port : family.inputs) {
      const sta::Pin* in
          = network_->findPin(inst, cell->findLibertyPort(port->name()));
      const auto it = in ? loads.find(graph->pinLoadVertex(in)) : loads.end();
      s_.inst_loads.push_back(it == loads.end() ? -1 : it->second);
      if (it != loads.end()) {
        s_.load_inst[it->second] = id;
      }
    }
    s_.inst_load_begin.push_back(s_.inst_loads.size());
  }
}

int SizingBuilder::findFamily(sta::LibertyCell* cell)
{
  const std::vector<sta::LibertyCell*>& cells = library_.equivCells(cell);
  if (cells.empty()) {
    return -1;
  }
  const auto [it, inserted] = family_ids_.try_emplace(
      cells.front(), static_cast<int>(families_.size()));
  if (!inserted) {
    return it->second;
  }
  Family family;
  sta::LibertyCellPortBitIterator port_iter(cells.front());
  while (port_iter.hasNext()) {
    const sta::LibertyPort* port = port_iter.next();
    if (port->isPwrGnd()) {
      continue;
    }
    if (port->direction()->isAnyOutput()) {
      family.outputs.push_back(port);
    } else if (port->direction()->isInput()) {
      family.inputs.push_back(port);
    }
  }
  const int id = families_.size();
  families_.push_back(std::move(family));
  family_cells_.emplace_back();

  CellFamily out{};
  out.slot_begin = s_.slot_inputs.size();
  int slot = 0;
  Family& f = families_.back();
  for (const sta::TimingArcSet* set : cells.front()->timingArcSets()) {
    if (set->role()->isTimingCheck()) {
      continue;
    }
    for (const sta::TimingArc* arc : set->arcs()) {
      f.arc_slots[arc] = slot++;
      const auto input = std::ranges::find(f.inputs, set->from());
      s_.slot_inputs.push_back(
          input == f.inputs.end() ? -1
                                  : static_cast<int>(input - f.inputs.begin()));
    }
  }
  s_.families.push_back(out);
  for (sta::LibertyCell* equiv : cells) {
    addCell(id, equiv);
  }
  f.usable = family_cells_[id].size();
  addSwapPairs(id);
  return id;
}

bool SizingBuilder::addCell(int family_id, sta::LibertyCell* cell)
{
  Family& family = families_[family_id];
  sta::LibertyCell* first = library_.equivCells(cell).front();
  odb::dbMaster* master = network_->staToDb(cell);
  if (master == nullptr) {
    return false;
  }

  CellData data;
  data.cell = cell;
  data.width = static_cast<float>(master->getWidth()) / site_width_;
  std::vector<std::pair<const sta::TimingArc*, int>> slots;
  int slot = 0;
  for (sta::TimingArcSet* set : first->timingArcSets()) {
    if (set->role()->isTimingCheck()) {
      continue;
    }
    const sta::TimingArcSet* to_set = cell->findTimingArcSet(set);
    if (to_set == nullptr || to_set->arcs().size() != set->arcs().size()) {
      return false;
    }
    for (size_t i = 0; i < set->arcs().size(); i++) {
      const sta::TimingArc* from = set->arcs()[i];
      const sta::TimingArc* to = to_set->arcs()[i];
      if (from->fromEdge() != to->fromEdge()
          || from->toEdge() != to->toEdge()) {
        return false;
      }
      slots.emplace_back(to, slot++);
      data.models.push_back(tables_.gateModels(to));
    }
  }
  for (const sta::LibertyPort* input : family.inputs) {
    const sta::LibertyPort* port = cell->findLibertyPort(input->name());
    if (port == nullptr) {
      return false;
    }
    for (const sta::Scene* scene : scenes_) {
      for (const sta::MinMax* min_max : sta::MinMax::range()) {
        for (const sta::RiseFall* rf : sta::RiseFall::range()) {
          data.caps.push_back(
              port->scenePort(scene, min_max)->capacitance(rf, min_max));
        }
      }
    }
  }
  for (const sta::LibertyPort* output : family.outputs) {
    const sta::LibertyPort* port = cell->findLibertyPort(output->name());
    if (port == nullptr) {
      return false;
    }
    for (const sta::Scene* scene : scenes_) {
      const sta::MinMax* max = sta::MinMax::max();
      data.energy.push_back(
          tables_.energyTable(port->scenePort(scene, max)->libertyCell(),
                              port->scenePort(scene, max)));
      data.max_caps.push_back(DrvChecker::kCapMargin
                              * library_.capLimit(port, scene));
    }
  }
  for (const sta::Scene* scene : scenes_) {
    // Average over the states. STA has the actual ones.
    const sta::LibertyCell* scene_cell
        = cell->sceneCell(scene, sta::MinMax::max());
    double sum = 0.0;
    int count = 0;
    for (const sta::LeakagePower& power : scene_cell->leakagePowers()) {
      if (power.when() != nullptr && power.power() > 0.0f) {
        sum += power.power();
        count++;
      }
    }
    data.leakage.push_back(count > 0 ? sum / count
                                     : CellLibrary::leakage(scene_cell));
  }

  for (const auto& [arc, id] : slots) {
    family.arc_slots[arc] = id;
  }
  cell_ids_[cell]
      = {family_id, static_cast<int>(family_cells_[family_id].size())};
  family_cells_[family_id].push_back(std::move(data));
  return true;
}

void SizingBuilder::addSwapPairs(int family_id)
{
  const Family& family = families_[family_id];
  CellFamily& out = s_.families[family_id];
  out.pair_begin = s_.swap_pairs.size();
  const int count = family.inputs.size();
  if (!options_.swap_pins || count > 10) {
    return;
  }
  for (int i = 0; i < count; i++) {
    for (int j = i + 1; j < count; j++) {
      bool same = true;
      for (const sta::LibertyPort* output : family.outputs) {
        const sta::FuncExpr* function = output->function();
        if (function == nullptr) {
          same = false;
          break;
        }
        for (uint32_t v = 0; same && v < 1u << count; v++) {
          const uint32_t swapped = (v & ~(1u << i) & ~(1u << j))
                                   | (v >> i & 1) << j | (v >> j & 1) << i;
          same = evaluate(function, family.inputs, v)
                 == evaluate(function, family.inputs, swapped);
        }
      }
      if (same) {
        s_.swap_pairs.push_back({i, j});
      }
    }
  }
}

void SizingBuilder::addLimits()
{
  sta_->checkSlewsPreamble();
  sta_->checkCapacitancesPreamble(scenes_);
  auto max_slew = [&](const sta::Vertex* vertex, sta::Scene* scene) {
    sta::Slew slew;
    float limit = 0.0f;
    float slack;
    const sta::RiseFall* rf = nullptr;
    const sta::Scene* found = nullptr;
    sta_->checkSlew(vertex->pin(),
                    {scene},
                    sta::MinMax::max(),
                    false,
                    slew,
                    limit,
                    slack,
                    rf,
                    found);
    return found && limit > 0.0f ? DrvChecker::kSlewMargin * limit : kNoValue;
  };
  std::vector<float> min_slew(scenes_.size(), kNoValue);
  for (int i = 0; i < g_.numNetlistLoads(); i++) {
    for (sta::Scene* scene : scenes_) {
      float limit = max_slew(g_.pin_vertices[i], scene);
      if (limit == kNoValue) {
        // Macro pins may have no limit.
        limit = max_slew(g_.driver_vertices[g_.load_driver[i]], scene);
      }
      s_.load_max_slew.push_back(limit);
      float& min = min_slew[scene->index()];
      min = std::min(min, limit);
    }
  }
  for (int i = 0; i < g_.num_spares; i++) {
    s_.load_max_slew.insert(
        s_.load_max_slew.end(), min_slew.begin(), min_slew.end());
  }
  for (int i = 0; i < g_.numNetlistDrivers(); i++) {
    for (sta::Scene* scene : scenes_) {
      float cap;
      float limit = 0.0f;
      float slack;
      const sta::RiseFall* rf = nullptr;
      const sta::Scene* found = nullptr;
      sta_->checkCapacitance(g_.driver_vertices[i]->pin(),
                             {scene},
                             sta::MinMax::max(),
                             cap,
                             limit,
                             slack,
                             rf,
                             found);
      s_.driver_max_cap.push_back(
          found && limit > 0.0f ? DrvChecker::kCapMargin * limit : kNoValue);
      s_.driver_max_slew.push_back(max_slew(g_.driver_vertices[i], scene));
    }
  }
  for (int i = g_.numNetlistDrivers(); i < g_.num_drivers; i++) {
    s_.driver_max_slew.insert(
        s_.driver_max_slew.end(), min_slew.begin(), min_slew.end());
  }
  s_.driver_max_cap.resize(static_cast<size_t>(g_.num_drivers) * scenes_.size(),
                           kNoValue);

  sta_->checkFanoutPreamble();
  // Limit other nets to the largest fanout of the input. Larger nets have much
  // longer wires after routing than estimated.
  int input_fanout = 1;
  for (int i = 0; i < g_.numNetlistDrivers(); i++) {
    if (s_.net_editable[i]) {
      input_fanout
          = std::max(input_fanout, g_.load_begin[i + 1] - g_.load_begin[i]);
    }
  }
  int min_fanout = input_fanout;
  for (int i = 0; i < g_.numNetlistDrivers(); i++) {
    int max_fanout = std::numeric_limits<int>::max();
    for (const sta::Mode* mode : sta_->modes()) {
      float fanout, limit, slack;
      sta_->checkFanout(g_.driver_vertices[i]->pin(),
                        mode,
                        sta::MinMax::max(),
                        fanout,
                        limit,
                        slack);
      if (DrvChecker::hasFanoutLimit(limit)) {
        max_fanout = std::min(max_fanout, static_cast<int>(limit));
      }
    }
    if (max_fanout == std::numeric_limits<int>::max()) {
      max_fanout = input_fanout;
    }
    s_.driver_max_fanout.push_back(max_fanout);
    min_fanout = std::min(min_fanout, max_fanout);
  }
  s_.driver_max_fanout.resize(g_.num_drivers, min_fanout);
}

// Load activities from STA once, since it would have to propagate them again
// after each netlist change.
void SizingBuilder::loadPower()
{
  power_.num_scenes = scenes_.size();
  for (int scene_index = 0; scene_index < power_.num_scenes; scene_index++) {
    const sta::Scene* scene = scenes_[scene_index];
    sta::PowerResult total, sequential, combinational, clock, macro, pad;
    sta_->power(scene, total, sequential, combinational, clock, macro, pad);
    power_.switching.push_back(total.switching());
    power_.internal.push_back(total.internal());
    power_.leakage.push_back(total.leakage());
    for (size_t i = 0; i < sta_insts_.size(); i++) {
      const CellFamily& family = s_.families[s_.inst_family[i]];
      const float average
          = s_.cell_leakage[static_cast<size_t>(family.cell_begin
                                                + s_.inst_cell[i])
                                * power_.num_scenes
                            + scene_index];
      const float leakage = sta_->power(sta_insts_[i], scene).leakage();
      power_.leakage_ratio[s_.insts[i]].push_back(
          average > 0.0f ? leakage / average : 1.0f);
    }
    for (int i = 0; i < g_.numNetlistDrivers(); i++) {
      const sta::Pin* pin = g_.driver_vertices[i]->pin();
      power_.density[pin].push_back(sta_->activity(pin, scene).density());
    }
  }
}

void SizingBuilder::addPower()
{
  if (power_.num_scenes == 0) {
    loadPower();
  }
  const int num_scenes = scenes_.size();
  s_.driver_density.resize(static_cast<size_t>(g_.num_drivers) * num_scenes);
  s_.switch_power.resize(static_cast<size_t>(g_.num_drivers) * num_scenes);
  for (const odb::dbInst* inst : s_.insts) {
    const auto it = power_.leakage_ratio.find(inst);
    for (int scene = 0; scene < num_scenes; scene++) {
      s_.inst_leakage.push_back(
          it == power_.leakage_ratio.end() ? 1.0f : it->second[scene]);
    }
  }
  for (int i = 0; i < g_.numNetlistDrivers(); i++) {
    const sta::Pin* pin = g_.driver_vertices[i]->pin();
    const auto it = power_.density.find(pin);
    if (network_->isTopLevelPort(pin) || it == power_.density.end()) {
      continue;
    }
    for (int scene = 0; scene < num_scenes; scene++) {
      const sta::LibertyCell* cell
          = network_->libertyPort(pin)->libertyCell()->sceneCell(
              scenes_[scene], sta::MinMax::max());
      const sta::OperatingConditions* conditions
          = cell->libertyLibrary()->defaultOperatingConditions();
      const float voltage = conditions ? conditions->voltage() : 0.0f;
      const float density = it->second[scene];
      const size_t index = static_cast<size_t>(i) * num_scenes + scene;
      s_.driver_density[index] = density;
      s_.switch_power[index] = 0.5f * voltage * voltage * density;
    }
  }
}

bool SizingBuilder::canSwap(int inst, const SwapPair& pair) const
{
  const int* loads = &s_.inst_loads[s_.inst_load_begin[inst]];
  const int load1 = loads[pair.input1];
  const int load2 = loads[pair.input2];
  if (load1 < 0 || load2 < 0
      || g_.fanout_begin[load1 + 1] - g_.fanout_begin[load1]
             != g_.fanout_begin[load2 + 1] - g_.fanout_begin[load2]) {
    return false;
  }
  // Exceptions and constants may differ between the pins.
  uint16_t slew_aps = 0xffff;
  uint16_t arrival_aps = 0xffff;
  uint16_t any_slew = 0;
  uint16_t any_arrival = 0;
  for (const int load : {load1, load2}) {
    for (int i = g_.fanout_begin[load]; i < g_.fanout_begin[load + 1]; i++) {
      const TimingArcData& arc = g_.arcs[g_.fanout_arcs[i]];
      slew_aps &= arc.slew_aps;
      arrival_aps &= arc.arrival_aps;
      any_slew |= arc.slew_aps;
      any_arrival |= arc.arrival_aps;
    }
  }
  return slew_aps == any_slew && arrival_aps == any_arrival;
}

void SizingBuilder::addMoves()
{
  s_.move_begin.push_back(0);
  for (int i = 0; i < s_.num_insts; i++) {
    const int family_id = s_.inst_family[i];
    if (options_.swap_cells) {
      for (int cell = 0; cell < families_[family_id].usable; cell++) {
        s_.moves.push_back({i, cell});
      }
    }
    const int pair_begin = s_.families[family_id].pair_begin;
    const int pair_end = family_id + 1 < static_cast<int>(s_.families.size())
                             ? s_.families[family_id + 1].pair_begin
                             : static_cast<int>(s_.swap_pairs.size());
    for (int pair = pair_begin; pair < pair_end; pair++) {
      if (canSwap(i, s_.swap_pairs[pair])) {
        s_.moves.push_back({i, -(pair - pair_begin) - 1});
      }
    }
    s_.move_begin.push_back(s_.moves.size());
  }
}

}  // namespace

SizingGraph makeSizingGraph(sta::dbSta* sta,
                            CellLibrary& library,
                            TimingGraph& graph,
                            PowerData& power,
                            const SizingMoves& moves)
{
  library.init();
  return SizingBuilder(sta, library, graph, power, moves).build();
}

}  // namespace opt
