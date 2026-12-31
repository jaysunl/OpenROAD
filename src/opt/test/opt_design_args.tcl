# opt_design argument checks
source "helpers.tcl"

read_liberty Nangate45/Nangate45_typ.lib
read_lef Nangate45/Nangate45.lef
read_def repair_drv1.def

catch { opt_design } msg
puts $msg

catch { opt_design -post_cts -setup_moves {size clone} } msg
puts $msg

catch { opt_design -post_cts -max_iterations -1 } msg
puts $msg
