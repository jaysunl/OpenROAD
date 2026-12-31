// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#pragma once

#include <vector>

#include "TimingGraph.h"
#include "odb/geom.h"

namespace sta {
class Scene;
}
namespace est {
class EstimateParasitics;
class SteinerTree;
}  // namespace est

namespace opt {

// Build the same RC network as
// EstimateParasitics::estimateWireParasiticSteiner.
class RcTreeBuilder
{
 public:
  RcTreeBuilder(est::EstimateParasitics* est,
                const std::vector<sta::Scene*>& scenes);

  // Append the RC tree of a net and set the node of each load. Return false if
  // the tree does not reach the driver.
  bool add(est::SteinerTree& tree,
           const odb::Point& driver,
           const std::vector<odb::Point>& loads,
           RcTrees& trees,
           std::vector<int>& load_nodes) const;
  // Same, but build a new Steiner tree.
  bool add(const odb::Point& driver,
           const std::vector<odb::Point>& loads,
           RcTrees& trees,
           std::vector<int>& load_nodes) const;

  double res(int scene, double dx, double dy) const
  {
    return dx * res_h_[scene] + dy * res_v_[scene];
  }
  double cap(int scene, double dx, double dy) const
  {
    return dx * cap_h_[scene] + dy * cap_v_[scene];
  }
  // Average of both directions, per dbu.
  float unitRes(int scene) const { return res(scene, 0.5, 0.5) * meters_; }
  float unitCap(int scene) const { return cap(scene, 0.5, 0.5) * meters_; }

 private:
  est::EstimateParasitics* est_;
  int num_scenes_;
  double meters_;  // per dbu
  std::vector<double> cut_res_;
  std::vector<double> res_h_;
  std::vector<double> res_v_;
  std::vector<double> cap_h_;
  std::vector<double> cap_v_;
};

}  // namespace opt
