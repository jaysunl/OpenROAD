%{
#include "ord/OpenRoad.hh"
#include "cod/ClockOptDesign.h"
%}

%include "../../Exception.i"

%inline %{

namespace cod {

void run_cmd()
{
  ord::OpenRoad::openRoad()->getClockOptDesign()->run();
}

}  // namespace cod

%}  // inline