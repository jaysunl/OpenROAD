#pragma once

namespace odb {
class dbDatabase;
class dbBlock;
} // namespace odb
namespace sta {
class dbSta;
}
namespace dpl {
class Opendp;
}
namespace est {
class EstimateParasitics;
}
namespace utl {
class Logger;
}

namespace cod {
  
class ClockOptDesign 
{
  public:
    ClockOptDesign(odb::dbDatabase* db,
                   sta::dbSta* sta,
                   dpl::Opendp* opendp,
                   est::EstimateParasitics* estimate_parasitics,
                   utl::Logger* logger);
  
    void run();
  
  private:
    odb::dbBlock* getBlock();

    odb::dbDatabase* db_ = nullptr;
    sta::dbSta* sta_ = nullptr;
    dpl::Opendp* opendp_ = nullptr;
    est::EstimateParasitics* estimate_parasitics_ = nullptr;
    utl::Logger* logger_ = nullptr;
};

} // namespace cod