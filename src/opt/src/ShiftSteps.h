// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#pragma once

#include "SizingSteps.h"
#include "TimerKernels.h"
#include "TimerSteps.h"

namespace opt {

// Score moves of an instance to nearby free sites.
struct ScoreShift
{
  OPT_HD static void run(const SizingView& s, int inst, int)
  {
    CellShift& best = s.shifts[inst];
    best = {0.0f, -1, 0};
    const int row = s.inst_row[inst];
    if (row < 0 || !s.isConnected(inst) || !canShift(s, inst)) {
      return;
    }
    const CellFamily& family = s.families[s.inst_family[inst]];
    const int width = s.cell_width[family.cell_begin + s.inst_cell[inst]];
    const SiteView& sites = s.sites;
    const int x = sites.x + s.inst_site[inst] * sites.spacing
                  + width * sites.spacing / 2;
    const int y = sites.row_y[row] + sites.height / 2;

    constexpr int kRings = 3;
    constexpr int kSteps[kRings] = {2, 6, 14};  // rows
    float target_gain = 0.0f;
    int target_dx = 0;
    int target_dy = 0;
    for (const int step : kSteps) {
      const int distance = step * sites.height;
      for (int i = 0; i < 9; i++) {
        const int dx = (i % 3 - 1) * distance;
        const int dy = (i / 3 - 1) * distance;
        const float gain = findGain(s, inst, x, y, width, dx, dy);
        if (gain > target_gain) {
          target_gain = gain;
          target_dx = dx;
          target_dy = dy;
        }
      }
    }
    if (target_gain <= 0.0f) {
      return;
    }
    const SiteView::Place place
        = sites.find(width, x + target_dx, y + target_dy, 3 * sites.height);
    if (place.row < 0) {
      return;
    }
    const float gain
        = findGain(s,
                   inst,
                   x,
                   y,
                   width,
                   (place.site - s.inst_site[inst]) * sites.spacing,
                   sites.row_y[place.row] - sites.row_y[row]);
    if (gain > 0.0f) {
      best = {gain, place.row, place.site};
    }
  }

 private:
  OPT_HD static float length(int dx, int dy)
  {
    return fabsf(static_cast<float>(dx)) + fabsf(static_cast<float>(dy));
  }

  OPT_HD static bool canShift(const SizingView& s, int inst)
  {
    const TimerView& t = s.t;
    for (int i = s.inst_load_begin[inst]; i < s.inst_load_begin[inst + 1];
         i++) {
      const int load = s.inst_loads[i];
      if (load >= 0
          && (t.links[load].driver < 0 || !s.net_complete[t.links[load].driver]
              || t.nets[t.links[load].driver].node_count == 0)) {
        return false;
      }
    }
    for (int i = s.inst_driver_begin[inst]; i < s.inst_driver_begin[inst + 1];
         i++) {
      const int driver = s.inst_drivers[i];
      if (driver >= 0
          && (!s.net_complete[driver] || t.nets[driver].node_count == 0)) {
        return false;
      }
    }
    return true;
  }

  // Objective change from the wires between the pins and their trees.
  OPT_HD static float findGain(const SizingView& s,
                               int inst,
                               int x,
                               int y,
                               int width,
                               int dx,
                               int dy)
  {
    const TimerView& t = s.t;
    double gain = 0.0;
    if (s.first_row[inst] >= 0) {
      const SiteView& sites = s.sites;
      const int first_x = sites.x + s.first_site[inst] * sites.spacing
                          + width * sites.spacing / 2;
      const int first_y = sites.row_y[s.first_row[inst]] + sites.height / 2;
      gain -= static_cast<double>(s.shift_weight)
              * (length(x + dx - first_x, y + dy - first_y)
                 - length(x - first_x, y - first_y));
      gain += s.width_weight * fmaxf(width - s.inst_width[inst], 0.0f);
    }
    for (int i = s.inst_load_begin[inst]; i < s.inst_load_begin[inst + 1];
         i++) {
      const int load = s.inst_loads[i];
      if (load < 0) {
        continue;
      }
      const float extra = loadLength(t, load, dx, dy);
      const int driver = t.links[load].driver;
      for (int k = 0; k < t.values(); k++) {
        const int scene = k >> 2;
        const size_t index = static_cast<size_t>(load) * t.values() + k;
        const float cap = extra * s.unit_cap[scene];
        gain += static_cast<double>(t.pin_cap_grad[index]) * cap;
        gain += static_cast<double>(sum(
                    t.pin_arrival_grad + index * t.num_classes, t.num_classes))
                * extra * s.unit_res[scene] * (t.pin_cap[index] + 0.5f * cap);
        gain += wireGain(s, driver, k, cap);
      }
    }
    for (int i = s.inst_driver_begin[inst]; i < s.inst_driver_begin[inst + 1];
         i++) {
      const int driver = s.inst_drivers[i];
      if (driver < 0) {
        continue;
      }
      const float extra = driverLength(t, driver, dx, dy);
      for (int k = 0; k < t.values(); k++) {
        const int scene = k >> 2;
        const size_t index = static_cast<size_t>(driver) * t.values() + k;
        const size_t root
            = static_cast<size_t>(t.nets[driver].node_begin) * t.values() + k;
        const float cap = extra * s.unit_cap[scene];
        gain += t.node_grad[root * 3] * cap;
        gain += static_cast<double>(
                    sum(t.driver_arrival_grad + index * t.num_classes,
                        t.num_classes))
                * extra * s.unit_res[scene]
                * (s.loadCap(driver, k) + 0.5f * cap);
        gain += wireGain(s, driver, k, cap);
      }
    }
    return gain;
  }

  OPT_HD static float sum(const float* values, int count)
  {
    float total = 0.0f;
    for (int i = 0; i < count; i++) {
      total += values[i];
    }
    return total;
  }

  // Power and limits.
  OPT_HD static double wireGain(const SizingView& s,
                                int driver,
                                int k,
                                float cap)
  {
    if ((k & 3) != 2) {
      return 0.0;
    }
    const size_t index
        = static_cast<size_t>(driver) * s.t.num_scenes + (k >> 2);
    if (!s.canAddLoad(driver, k, cap)) {
      return kInfeasible;
    }
    return -static_cast<double>(s.switching_weight[k >> 2])
           * s.switch_power[index] * cap;
  }

  // Wire length change of a net when a load moves. A leaf can get closer to its
  // parent, other pins leave a point behind.
  OPT_HD static float loadLength(const TimerView& t, int load, int dx, int dy)
  {
    const LoadLink& link = t.links[load];
    const size_t first = t.nets[link.driver].node_begin;
    const size_t node = first + link.node;
    const int x = t.node_x[node];
    const int y = t.node_y[node];
    const float distance = length(dx, dy);
    if (link.node == 0
        || t.node_end[first + t.node_parent[node]] != link.node + 1
        || t.node_parent[node] != link.node - 1) {
      return distance;
    }
    int from = t.node_parent[node];
    while (from > 0 && t.node_x[first + from] == x
           && t.node_y[first + from] == y) {
      from = t.node_parent[first + from];
    }
    const int from_x = t.node_x[first + from];
    const int from_y = t.node_y[first + from];
    return fminf(length(x + dx - from_x, y + dy - from_y)
                     - length(x - from_x, y - from_y),
                 distance);
  }

  OPT_HD static float driverLength(const TimerView& t,
                                   int driver,
                                   int dx,
                                   int dy)
  {
    const NetRange& net = t.nets[driver];
    const size_t first = net.node_begin;
    const int x = t.node_x[first];
    const int y = t.node_y[first];
    float extra = 0.0f;
    bool found = false;
    for (int i = 1; i < net.node_count; i++) {
      const size_t node = first + i;
      const size_t parent = first + t.node_parent[node];
      if (t.node_x[parent] == x && t.node_y[parent] == y
          && (t.node_x[node] != x || t.node_y[node] != y)) {
        extra += length(x + dx - t.node_x[node], y + dy - t.node_y[node])
                 - length(x - t.node_x[node], y - t.node_y[node]);
        found = true;
      }
    }
    const float distance = length(dx, dy);
    return found ? fminf(extra, distance) : distance;
  }
};

}  // namespace opt
