// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#pragma once

#include <cstdint>
#include <vector>

#include "GraphPatch.h"
#include "RcTree.h"
#include "TimingGraph.h"
#include "odb/geom.h"

namespace sta {
class dbSta;
}
namespace est {
class EstimateParasitics;
}

namespace opt {

// Editable nets of a timing graph. Collects the changes for the timer and can
// restore an earlier state.
class NetGraph
{
 public:
  NetGraph(sta::dbSta* sta,
           est::EstimateParasitics* est,
           const TimingGraph& graph,
           int threads);

  struct Edit
  {
    int driver;  // -1 leaves the loads without a net
    std::vector<int> loads;
  };
  // Connect loads to drivers and build new RC trees. A driver only keeps the
  // loads of its edit. Return false if there is no space.
  bool connect(const std::vector<Edit>& edits);
  // Set the pin locations of a spare gate.
  void setLocation(int driver, int load, const odb::Point& loc);

  void moveDriver(int driver, int dx, int dy)
  {
    driver_locs_[driver].addX(dx);
    driver_locs_[driver].addY(dy);
  }
  void moveLoad(int load, int dx, int dy)
  {
    load_locs_[load].addX(dx);
    load_locs_[load].addY(dy);
  }

  // Changes since the last call.
  GraphPatch takePatch();

  struct State
  {
    size_t changes = 0;
    size_t nodes = 0;
    size_t load_ids = 0;
    size_t wires = 0;
  };
  State state() const;
  void undo(const State& state);
  // Drop earlier states to free space.
  void commit();

  // commit() frees space.
  bool isAlmostFull() const { return usage() > 0.85; }

  int driver(int load) const { return links_[load].driver; }
  int node(int load) const { return links_[load].node; }
  int loadCount(int driver) const { return nets_[driver].load_count; }
  int load(int driver, int i) const
  {
    return load_ids_[nets_[driver].load_begin + i];
  }
  std::vector<int> loads(int driver) const;
  int subtreeEnd(int driver, int node) const
  {
    return nodes_.end[nets_[driver].node_begin + node];
  }
  odb::Point nodeLocation(int driver, int node) const;
  const odb::Point& driverLocation(int driver) const
  {
    return driver_locs_[driver];
  }
  const odb::Point& loadLocation(int load) const { return load_locs_[load]; }
  const RcTreeBuilder& rcTrees() const { return rc_trees_; }

 private:
  struct Change
  {
    int net;   // or -1
    int load;  // or -1
    NetRange range;
    LoadLink link;
  };
  void setNet(int driver, const NetRange& range);
  void setLink(int load, const LoadLink& link);
  void findLevels(GraphPatch& patch) const;
  double usage() const;
  void compact();

  const TimingGraph& graph_;
  RcTreeBuilder rc_trees_;
  int threads_;
  std::vector<odb::Point> driver_locs_;
  std::vector<odb::Point> load_locs_;
  std::vector<int> driver_level_;

  std::vector<NetRange> nets_;
  std::vector<LoadLink> links_;
  std::vector<int> load_ids_;
  std::vector<TimingWire> wires_;
  std::vector<int> node_drivers_;
  RcTrees nodes_;

  std::vector<Change> journal_;
  std::vector<int> changed_nets_;
  std::vector<int> changed_loads_;
  // Sizes already sent to the timer.
  size_t sent_load_ids_;
  size_t sent_wires_;
  size_t sent_nodes_;
};

}  // namespace opt
