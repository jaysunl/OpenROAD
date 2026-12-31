// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include "NetlistEditor.h"

#include <algorithm>
#include <string>
#include <vector>

#include "db_sta/dbNetwork.hh"
#include "odb/db.h"
#include "odb/dbTypes.h"
#include "sta/Liberty.hh"

namespace opt {

NetlistEditor::NetlistEditor(sta::dbNetwork* db_network)
    : db_network_(db_network)
{
}

void NetlistEditor::setNamePrefix(const std::string& mode, Phase phase)
{
  switch (phase) {
    case Phase::kDrv:
      inst_prefix_ = mode + "FE_OFC";
      net_prefix_ = mode + "FE_OFN";
      break;
    case Phase::kSetup:
      inst_prefix_ = mode + "FE_OCPC";
      net_prefix_ = mode + "FE_OCPN";
      break;
    case Phase::kHold:
      inst_prefix_ = mode + "FE_PHC";
      net_prefix_ = mode + "FE_PHN";
      break;
  }
}

void NetlistEditor::swapMaster(odb::dbInst* inst, sta::LibertyCell* cell)
{
  inst->swapMaster(db_network_->staToDb(cell));
}

void NetlistEditor::place(odb::dbInst* inst, const odb::Point& center)
{
  odb::dbMaster* master = inst->getMaster();
  const int w = static_cast<int>(master->getWidth());
  const int h = static_cast<int>(master->getHeight());
  const odb::Rect core = block_->getCoreArea();
  const int x = std::clamp(center.x() - w / 2, core.xMin(), core.xMax() - w);
  const int y = std::clamp(center.y() - h / 2, core.yMin(), core.yMax() - h);
  inst->setLocation(x, y);
  inst->setPlacementStatus(odb::dbPlacementStatus::PLACED);
}

const sta::Pin* NetlistEditor::insertBuffer(odb::dbNet* in_net,
                                            sta::LibertyCell* cell,
                                            const odb::Point& loc,
                                            odb::dbNet*& out_net)
{
  const odb::dbNameUniquifyType uniquify(odb::dbNameUniquifyType::ALWAYS);
  const std::string inst_name = inst_prefix_ + "buf";
  const std::string net_name = net_prefix_ + "net";
  odb::dbInst* buf = odb::dbInst::create(
      block_, db_network_->staToDb(cell), inst_name.c_str(), uniquify);
  out_net = odb::dbNet::create(block_, net_name.c_str(), uniquify);
  if (buf == nullptr || out_net == nullptr) {
    return nullptr;
  }
  place(buf, loc);
  sta::LibertyPort *in, *out;
  cell->bufferPorts(in, out);
  buf->findITerm(in->name().c_str())->connect(in_net);
  odb::dbITerm* out_term = buf->findITerm(out->name().c_str());
  out_term->connect(out_net);
  return db_network_->dbToSta(out_term);
}

const sta::Pin* NetlistEditor::insertBuffer(odb::dbNet* in_net,
                                            sta::LibertyCell* cell,
                                            const odb::Point& loc,
                                            odb::dbOrientType orient,
                                            odb::dbNet*& out_net)
{
  const sta::Pin* pin = insertBuffer(in_net, cell, loc, out_net);
  if (pin != nullptr) {
    odb::dbInst* inst = db_network_->staToDb(db_network_->instance(pin));
    inst->setLocationOrient(orient);
  }
  return pin;
}

void NetlistEditor::removeBuffers(const std::vector<const sta::Pin*>& out_pins)
{
  std::vector<odb::dbInst*> insts;
  std::vector<odb::dbNet*> nets;
  for (const sta::Pin* pin : out_pins) {
    insts.push_back(db_network_->staToDb(db_network_->instance(pin)));
    nets.push_back(db_network_->staToDb(db_network_->net(pin)));
  }
  for (odb::dbInst* inst : insts) {
    odb::dbInst::destroy(inst);
  }
  for (odb::dbNet* net : nets) {
    odb::dbNet::destroy(net);
  }
}

void NetlistEditor::moveLoad(const sta::Pin* load, odb::dbNet* to)
{
  odb::dbITerm* iterm = nullptr;
  odb::dbBTerm* bterm = nullptr;
  odb::dbModITerm* moditerm = nullptr;
  db_network_->staToDb(load, iterm, bterm, moditerm);
  if (iterm && iterm->getNet() != to) {
    iterm->disconnect();
    iterm->connect(to);
  }
}

}  // namespace opt
