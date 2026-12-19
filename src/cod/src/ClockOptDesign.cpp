#include "cod/ClockOptDesign.h"

#include "db_sta/dbSta.hh"
#include "odb/db.h"
#include "sta/Delay.hh"
#include "sta/MinMax.hh"
#include "utl/Logger.h"

namespace cod {

ClockOptDesign::ClockOptDesign(odb::dbDatabase* db,
                               sta::dbSta* sta,
                               dpl::Opendp* opendp,
                               est::EstimateParasitics* estimate_parasitics,
                               utl::Logger* logger)
    : db_(db),
      sta_(sta),
      opendp_(opendp),
      estimate_parasitics_(estimate_parasitics),
      logger_(logger)
{
}

odb::dbBlock* ClockOptDesign::getBlock()
{
  odb::dbChip* chip = db_->getChip();
  if (chip == nullptr || chip->getBlock() == nullptr) {
    logger_->error(utl::COD, 1, "No design loaded.");
  }
  return chip->getBlock();
}

void ClockOptDesign::run()
{
  odb::dbBlock* block = getBlock();
  logger_->info(utl::COD,
                2,
                "Running clock_opt_design on {} ({} instances).",
                block->getName(),
                block->getInsts().size());

  const sta::Slack wns = sta_->worstSlack(sta::MinMax::max());
  const sta::Slack tns = sta_->totalNegativeSlack(sta::MinMax::max());
  logger_->info(utl::COD,
                3,
                "Setup WNS {:.3f} ns, TNS {:.3f} ns.",
                sta::delayAsFloat(wns) * 1e9,
                sta::delayAsFloat(tns) * 1e9);

  // TODO: sizing / buffering / pin swapping goes here.
}

} // namespace cod