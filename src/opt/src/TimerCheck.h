// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#pragma once

namespace sta {
class dbSta;
}
namespace est {
class EstimateParasitics;
}
namespace utl {
class Logger;
}

namespace opt {

// Compare the sizing timer with OpenSTA.
void checkTimer(sta::dbSta* sta,
                est::EstimateParasitics* estimate_parasitics,
                utl::Logger* logger,
                int threads);

}  // namespace opt
