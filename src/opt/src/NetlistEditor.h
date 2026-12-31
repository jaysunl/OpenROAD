// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#pragma once

#include <string>
#include <vector>

#include "odb/dbTypes.h"
#include "odb/geom.h"

namespace odb {
class dbBlock;
class dbInst;
class dbNet;
}  // namespace odb
namespace sta {
class dbNetwork;
class LibertyCell;
class Pin;
}  // namespace sta

namespace opt {

enum class Phase
{
  kDrv,
  kSetup,
  kHold
};

class NetlistEditor
{
 public:
  explicit NetlistEditor(sta::dbNetwork* db_network);
  void setBlock(odb::dbBlock* block) { block_ = block; }
  // Prefix of new names, e.g. post_ctsFE_OFC.
  void setNamePrefix(const std::string& mode, Phase phase);

  void swapMaster(odb::dbInst* inst, sta::LibertyCell* cell);
  const sta::Pin* insertBuffer(odb::dbNet* in_net,
                               sta::LibertyCell* cell,
                               const odb::Point& loc,
                               odb::dbNet*& out_net);
  // Same, but at the center of legal sites.
  const sta::Pin* insertBuffer(odb::dbNet* in_net,
                               sta::LibertyCell* cell,
                               const odb::Point& loc,
                               odb::dbOrientType orient,
                               odb::dbNet*& out_net);
  // Loads must be moved to another net first.
  void removeBuffers(const std::vector<const sta::Pin*>& out_pins);
  void moveLoad(const sta::Pin* load, odb::dbNet* to);

 private:
  void place(odb::dbInst* inst, const odb::Point& center);

  sta::dbNetwork* db_network_;
  odb::dbBlock* block_ = nullptr;
  std::string inst_prefix_;
  std::string net_prefix_;
};

}  // namespace opt
