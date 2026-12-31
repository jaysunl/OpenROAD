// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include "RcTree.h"

#include <algorithm>
#include <cstdlib>
#include <map>
#include <memory>
#include <utility>
#include <vector>

#include "est/EstimateParasitics.h"
#include "est/SteinerTree.h"
#include "odb/db.h"
#include "sta/Scene.hh"

namespace opt {

RcTreeBuilder::RcTreeBuilder(est::EstimateParasitics* est,
                             const std::vector<sta::Scene*>& scenes)
    : est_(est),
      num_scenes_(scenes.size()),
      meters_(1e-6 / est->getBlock()->getDbUnitsPerMicron())
{
  for (sta::Scene* scene : scenes) {
    cut_res_.push_back(
        std::max(est->computeAverageCutResistance(scene), 1.0e-3));
    res_h_.push_back(est->wireSignalHResistance(scene));
    res_v_.push_back(est->wireSignalVResistance(scene));
    cap_h_.push_back(est->wireSignalHCapacitance(scene));
    cap_v_.push_back(est->wireSignalVCapacitance(scene));
  }
}

bool RcTreeBuilder::add(est::SteinerTree& tree,
                        const odb::Point& driver,
                        const std::vector<odb::Point>& loads,
                        RcTrees& trees,
                        std::vector<int>& load_nodes) const
{
  struct Branch
  {
    int to;
    int dx;
    int dy;
    bool is_pin;
  };
  const int num_points = tree.getMaxIndex() + 1;
  std::vector<std::vector<Branch>> adjacent(num_points);
  std::vector<odb::Point> locs(num_points);
  // Pins connect to the first point at their location.
  std::map<std::pair<int, int>, int> pin_points;
  const int degree = tree.fluteTree().deg;
  auto visit = [&](int point, const odb::Point& loc) {
    locs[point] = loc;
    if (point < degree) {
      pin_points.try_emplace({loc.x(), loc.y()}, point);
    }
  };
  for (int i = 0; i < tree.branchCount(); i++) {
    odb::Point loc1, loc2;
    int point1, point2, length;
    tree.branch(i, loc1, point1, loc2, point2, length);
    visit(point1, loc1);
    visit(point2, loc2);
    if (point1 != point2) {
      const int dx = std::abs(loc1.x() - loc2.x());
      const int dy = std::abs(loc1.y() - loc2.y());
      adjacent[point1].push_back({point2, dx, dy, false});
      adjacent[point2].push_back({point1, dx, dy, false});
    }
  }
  const auto root = pin_points.find({driver.x(), driver.y()});
  if (root == pin_points.end()) {
    return false;
  }
  auto add_pin = [&](int point) {
    const int pin = adjacent.size();
    locs.push_back(locs[point]);
    adjacent.push_back({{point, 0, 0, true}});
    adjacent[point].push_back({pin, 0, 0, true});
    return pin;
  };
  const int driver_pin = add_pin(root->second);
  std::vector<int> pins;
  pins.reserve(loads.size());
  for (const odb::Point& loc : loads) {
    const auto it = pin_points.find({loc.x(), loc.y()});
    pins.push_back(it == pin_points.end() ? -1 : add_pin(it->second));
  }

  const size_t first = trees.parent.size();
  std::vector<int> ids(adjacent.size(), -1);
  struct Item
  {
    int point;
    int parent;  // node
    Branch branch;
  };
  std::vector<Item> stack{{driver_pin, -1, {}}};
  while (!stack.empty()) {
    const Item item = stack.back();
    stack.pop_back();
    if (ids[item.point] >= 0) {
      continue;
    }
    const int node = trees.parent.size() - first;
    ids[item.point] = node;
    trees.parent.push_back(item.parent);
    trees.end.push_back(node + 1);
    trees.x.push_back(locs[item.point].x());
    trees.y.push_back(locs[item.point].y());
    const Branch& to = item.branch;
    for (int s = 0; s < num_scenes_; s++) {
      double res = 0.0;
      double cap = 0.0;
      if (item.parent >= 0) {
        res = to.is_pin ? cut_res_[s] : 1.0e-3;
        if (to.dx + to.dy > 0) {
          res = this->res(s, to.dx * meters_, to.dy * meters_);
          cap = this->cap(s, to.dx * meters_, to.dy * meters_);
        }
        trees.cap[(first + item.parent) * num_scenes_ + s] += cap / 2.0;
      }
      trees.res.push_back(res);
      trees.cap.push_back(cap / 2.0);
    }
    for (auto it = adjacent[item.point].rbegin();
         it != adjacent[item.point].rend();
         ++it) {
      if (ids[it->to] < 0) {
        stack.push_back({it->to, node, *it});
      }
    }
  }
  for (size_t i = trees.parent.size() - 1; i > first; i--) {
    int& end = trees.end[first + trees.parent[i]];
    end = std::max(end, trees.end[i]);
  }
  for (const int pin : pins) {
    load_nodes.push_back(pin >= 0 && ids[pin] >= 0 ? ids[pin] : 0);
  }
  return true;
}

bool RcTreeBuilder::add(const odb::Point& driver,
                        const std::vector<odb::Point>& loads,
                        RcTrees& trees,
                        std::vector<int>& load_nodes) const
{
  std::unique_ptr<est::SteinerTree> tree(est_->makeSteinerTree(driver, loads));
  return tree != nullptr && add(*tree, driver, loads, trees, load_nodes);
}

}  // namespace opt
