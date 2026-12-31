// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#pragma once

#include <memory>
#include <set>
#include <utility>
#include <vector>

#include "odb/geom.h"

namespace sta {
class dbSta;
class dbNetwork;
class Network;
class Pin;
class Scene;
class LibertyCell;
class LibertyPort;
}  // namespace sta
namespace est {
class EstimateParasitics;
class SteinerTree;
}  // namespace est

namespace opt {

class CellLibrary;
struct DrvStatus;

struct BtNode
{
  enum Kind
  {
    kLoad,
    kBuffer,
    kJunction
  };
  Kind kind;
  odb::Point loc;
  const sta::Pin* load = nullptr;
  sta::LibertyCell* buffer = nullptr;
  std::shared_ptr<const BtNode> a, b;  // b is only used by kJunction
};
using BtNodePtr = std::shared_ptr<const BtNode>;

struct BufferPlan
{
  bool feasible = false;
  BtNodePtr root;
  float cost = 0.0f;  // buffer area
  int buffers = 0;
  float slack = 0.0f;
};

// Van Ginneken buffering on the Steiner tree of a net.
class BufferTree
{
 public:
  BufferTree(sta::dbSta* sta,
             est::EstimateParasitics* est,
             const CellLibrary& lib);
  BufferPlan plan(const sta::Pin* drvr,
                  const DrvStatus& status,
                  int dbu_per_um);

  static constexpr float kSlackThreshold = 5e-12f;  // 5 ps
  static constexpr float kSegLenUm = 20.0f;
  static constexpr size_t kMaxOptions = 32;
  static constexpr int kMaxLoads = 500;

 private:
  struct Option
  {
    float cap;
    float req;
    float cost;
    int fanout;
    int buffers;
    BtNodePtr node;
  };
  using Options = std::vector<Option>;

  Options build(est::SteinerTree* tree, int from, int to);
  Option loadOption(const sta::Pin* pin, const odb::Point& loc) const;
  Options merge(const Options& a, const Options& b);
  Options addWire(Options opts, odb::Point child, const odb::Point& parent);
  void wire(Options& opts, int len_dbu) const;
  Options withBuffers(const Options& opts, const odb::Point& loc);
  void prune(Options& opts) const;
  float driveLimit(const sta::LibertyPort* out) const;
  float drvrDelay(float cap) const;
  float loadRequired(const sta::Pin* pin) const;

  sta::dbSta* sta_;
  sta::dbNetwork* db_network_;
  sta::Network* network_;
  est::EstimateParasitics* est_;
  const CellLibrary& lib_;

  const sta::Scene* scene_ = nullptr;
  const sta::LibertyPort* drvr_port_ = nullptr;
  float slew_target_ = 0.0f;
  float in_slew_ = 0.0f;
  int fanout_limit_ = 0;
  double r_per_m_ = 0.0, c_per_m_ = 0.0, dbu_to_m_ = 0.0;
  int seg_len_dbu_ = 0;
  float drvr_max_load_ = 0.0f;
  float max_drivable_ = 0.0f;
  std::vector<float> buf_max_load_;
  std::vector<std::vector<int>> adj_;
  std::set<std::pair<int, int>> visited_;
};

}  // namespace opt
