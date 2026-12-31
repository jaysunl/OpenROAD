// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#pragma once

#include <algorithm>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include "BufferTree.h"
#include "DrvChecker.h"
#include "NetlistEditor.h"

namespace odb {
class dbDatabase;
class dbBlock;
class dbNet;
}  // namespace odb
namespace sta {
class dbSta;
class dbNetwork;
class Network;
class LibertyCell;
class Pin;
class Scene;
}  // namespace sta
namespace est {
class EstimateParasitics;
}
namespace dpl {
class Opendp;
}
namespace utl {
class Logger;
}

namespace opt {

class CellLibrary;

class DrvRepair
{
 public:
  DrvRepair(odb::dbDatabase* db,
            sta::dbSta* sta,
            est::EstimateParasitics* est,
            dpl::Opendp* opendp,
            utl::Logger* logger,
            CellLibrary& lib);
  void run(const std::string& mode, int max_passes, bool verbose);
  // Fix violations added by later phases.
  void fixNewViolations();

  static constexpr int kDefaultPasses = 3;
  static constexpr int kMaxUpsizeTries = 5;
  static constexpr int kMaxDownsizeTries = 2;
  static constexpr float kSlewGuess = 1.05f;        // estimate error
  static constexpr float kSlackTolerance = 5e-12f;  // 5 ps
  static constexpr float kRecoverSlack = 20e-12f;   // 20 ps

 private:
  enum class Stage
  {
    kSmallCell,
    kLargeCell,
    kBuffer,
    kAnyCell,
    kDownsize,
    kDone
  };
  // A net and the fix to try in this round.
  struct Job
  {
    const sta::Pin* drvr = nullptr;
    bool can_resize = false;
    bool can_buffer = false;
    Stage stage = Stage::kSmallCell;
    size_t next_cell = 0;
    int tries = 0;
    BufferPlan plan;
    sta::LibertyCell* cell = nullptr;  // nullptr to insert the buffers of plan
    sta::LibertyCell* old_cell = nullptr;
    std::vector<const sta::Pin*> new_drvrs;
    // State before the fix, drvr is first.
    std::vector<const sta::Pin*> affected;
    std::vector<DrvStatus> status;
    std::vector<float> slack;
    std::vector<float> added_cap;  // by this fix
    std::vector<float> total_cap;  // by all fixes of the round
    bool accepted = false;
    // The fix failed on a fanin net.
    const sta::Pin* full_net = nullptr;
    float full_cap = 0.0f;
    bool retry = false;
  };
  // Input cap that can be added to a net, learned from failed fixes.
  struct NetRoom
  {
    float fail = 1e30f;   // this much is too much
    float limit = 1e30f;  // for several fixes together

    void fails(float cap)
    {
      fail = std::min(fail, cap);
      limit = 0.5f * fail;
    }
    void uses(float cap)
    {
      fail -= cap;
      limit = 0.5f * fail;
    }
  };
  // Load of a driver in one scene.
  struct SceneLoad
  {
    const sta::Scene* scene = nullptr;
    float cap = 0.0f;
    float in_slew = 0.0f;
    float drvr_slew = 0.0f;
    float load_slew = 0.0f;
    float table_delay = 0.0f;
    float table_slew = 0.0f;
  };

  std::vector<const sta::Pin*> collect();
  bool skip(const sta::Pin* drvr) const;
  // Why a driver could not be fixed in the last pass.
  struct Failure
  {
    const char* buffer = nullptr;
    const char* resize = nullptr;
  };

  // Return the reason, or nullptr if allowed.
  const char* resizeBlocked(const sta::Pin* drvr) const;
  const char* bufferBlocked(const sta::Pin* drvr) const;
  void repairNets(const std::vector<const sta::Pin*>& drvrs);
  std::vector<Job*> pickJobs(
      std::vector<Job>& jobs,
      const std::unordered_map<const sta::Pin*, NetRoom>& rooms);
  // Find the next fix to try. Return false if there is none.
  bool propose(Job& job, const DrvStatus& status);
  // Only finds cells with extra area in [min_extra_area, max_extra_area).
  bool findUpsize(Job& job,
                  const DrvStatus& status,
                  float min_extra_area,
                  float max_extra_area);
  bool findDownsize(Job& job, const DrvStatus& status);
  void apply(Job& job);
  bool accept(Job& job);
  void undo(Job& job);
  void nextFix(Job& job);
  void finish(Job& job);
  void moveLoads(const BtNodePtr& node, odb::dbNet* net);

  std::vector<float> addedCaps(const Job& job) const;
  std::vector<SceneLoad> sceneLoads(const sta::Pin* drvr) const;
  bool capBlocks(const std::vector<SceneLoad>& loads,
                 const sta::Pin* drvr,
                 const sta::LibertyCell* cand) const;
  bool slewBlocks(const std::vector<SceneLoad>& loads,
                  const sta::Pin* drvr,
                  const sta::LibertyCell* cand,
                  float limit) const;
  float delayIncrease(const std::vector<SceneLoad>& loads,
                      const sta::Pin* drvr,
                      const sta::LibertyCell* cand) const;
  std::vector<const sta::Pin*> affectedDrivers(const sta::Pin* drvr) const;
  std::vector<const sta::Pin*> applyPlan(const BufferPlan& plan,
                                         const sta::Pin* drvr);
  void applyNode(const BtNodePtr& node,
                 odb::dbNet* net,
                 std::vector<const sta::Pin*>& new_drvrs);
  float driverSlack(const sta::Pin* drvr) const;
  void update();
  void ensureTimingValid();
  void legalize();
  void reportSummary(const std::vector<const sta::Pin*>& drvrs) const;

  odb::dbDatabase* db_;
  sta::dbSta* sta_;
  sta::dbNetwork* db_network_;
  sta::Network* network_;
  est::EstimateParasitics* est_;
  dpl::Opendp* opendp_;
  utl::Logger* logger_;
  odb::dbBlock* block_ = nullptr;

  CellLibrary& lib_;
  DrvChecker checker_;
  BufferTree tree_;
  NetlistEditor editor_;

  int upsized_ = 0;
  int buffered_nets_ = 0;
  int inserted_buffers_ = 0;
  int downsized_ = 0;

  bool timing_stale_ = false;
  float min_buffer_area_ = 0.0f;
  std::unordered_map<const sta::Pin*, Failure> failures_;
  std::unordered_set<const sta::Pin*> unfixed_;
};

}  // namespace opt