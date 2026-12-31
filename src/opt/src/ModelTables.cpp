// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include "ModelTables.h"

#include <algorithm>

#include "TimerKernels.h"
#include "TimingGraph.h"
#include "sta/InternalPower.hh"
#include "sta/Liberty.hh"
#include "sta/MinMax.hh"
#include "sta/Scene.hh"
#include "sta/Sdc.hh"
#include "sta/TableModel.hh"
#include "sta/TimingArc.hh"

namespace opt {

int ModelTables::gateModels(const sta::TimingArc* arc)
{
  const auto [it, inserted]
      = arc_models_.try_emplace(arc, static_cast<int>(g_.models.size()));
  if (!inserted) {
    return it->second;
  }
  const sta::LibertyCell* cell = arc->from()->libertyCell();
  g_.models.resize(g_.models.size() + g_.num_aps);
  for (const sta::Scene* scene : scenes_) {
    for (const sta::MinMax* min_max : sta::MinMax::range()) {
      const sta::GateTableModel* gate = arc->gateTableModel(scene, min_max);
      if (gate != nullptr) {
        const sta::Pvt* pvt = scene->sdc()->operatingConditions(min_max);
        ArcModel& model
            = g_.models[it->second + scene->dcalcAnalysisPtIndex(min_max)];
        model.delay = addTable(gate->delayModel(), cell, pvt);
        model.slew = addTable(gate->slewModel(), cell, pvt);
      }
    }
  }
  return it->second;
}

int ModelTables::addTable(const sta::TableModel* model,
                          const sta::LibertyCell* cell,
                          const sta::Pvt* pvt)
{
  if (model == nullptr) {
    return -1;
  }
  const auto [it, inserted] = table_ids_.try_emplace(model, -1);
  if (!inserted) {
    return it->second;
  }

  auto is_first = [](const sta::TableAxis* axis) {
    const sta::TableAxisVariable var = axis->variable();
    return var == sta::TableAxisVariable::input_transition_time
           || var == sta::TableAxisVariable::input_net_transition
           || var == sta::TableAxisVariable::related_pin_transition;
  };
  auto is_second = [](const sta::TableAxis* axis) {
    const sta::TableAxisVariable var = axis->variable();
    return var == sta::TableAxisVariable::total_output_net_capacitance
           || var == sta::TableAxisVariable::constrained_pin_transition;
  };

  const sta::TableAxis* first = nullptr;
  const sta::TableAxis* second = nullptr;
  bool swapped = false;
  const int order = model->order();
  for (int i = 0; i < std::min(order, 2); i++) {
    const sta::TableAxis* axis = i == 0 ? model->axis1() : model->axis2();
    if (is_first(axis) && first == nullptr) {
      first = axis;
      swapped = i == 1;
    } else if (is_second(axis) && second == nullptr) {
      second = axis;
    } else {
      skipped_++;
      return -1;
    }
  }
  if (order > 2) {
    skipped_++;
    return -1;
  }
  if (order == 1) {
    swapped = false;
  }

  TimingTable table;
  table.size1 = first ? first->size() : 1;
  table.size2 = second ? second->size() : 1;
  table.offset = g_.table_data.size();
  auto add_axis = [&](const sta::TableAxis* axis) {
    if (axis != nullptr) {
      g_.table_data.insert(
          g_.table_data.end(), axis->values().begin(), axis->values().end());
    } else {
      g_.table_data.push_back(0.0f);
    }
  };
  add_axis(first);
  add_axis(second);
  // findValue applies the scale factors of the operating conditions.
  for (int i = 0; i < table.size1; i++) {
    for (int j = 0; j < table.size2; j++) {
      const float x1 = first ? first->axisValue(i) : 0.0f;
      const float x2 = second ? second->axisValue(j) : 0.0f;
      float value;
      if (order == 1) {
        value = model->findValue(cell, pvt, first ? x1 : x2, 0.0f, 0.0f);
      } else if (swapped) {
        value = model->findValue(cell, pvt, x2, x1, 0.0f);
      } else {
        value = model->findValue(cell, pvt, x1, x2, 0.0f);
      }
      g_.table_data.push_back(value);
    }
  }
  it->second = g_.tables.size();
  g_.tables.push_back(table);
  return it->second;
}

int ModelTables::energyTable(const sta::LibertyCell* cell,
                             const sta::LibertyPort* port)
{
  std::vector<int> ids;
  for (const sta::InternalPower* power : cell->internalPowers(port)) {
    if (power->relatedPort() == nullptr) {
      continue;
    }
    for (const sta::RiseFall* rf : sta::RiseFall::range()) {
      const sta::TableModel* model = power->model(rf).model();
      const int id = model ? addTable(model, cell, nullptr) : -1;
      if (id >= 0) {
        ids.push_back(id);
      }
    }
  }
  if (ids.empty()) {
    return -1;
  }
  TimingTable table = g_.tables[ids.front()];
  const int axes = table.size1 + table.size2;
  std::vector<float> data(g_.table_data.begin() + table.offset,
                          g_.table_data.begin() + table.offset + axes);
  for (int i = 0; i < table.size1; i++) {
    for (int j = 0; j < table.size2; j++) {
      double sum = 0.0;
      for (const int id : ids) {
        sum += lookup(g_.tables[id],
                      g_.table_data.data(),
                      data[i],
                      data[table.size1 + j]);
      }
      data.push_back(sum / ids.size());
    }
  }
  table.offset = g_.table_data.size();
  g_.table_data.insert(g_.table_data.end(), data.begin(), data.end());
  g_.tables.push_back(table);
  return g_.tables.size() - 1;
}

}  // namespace opt
