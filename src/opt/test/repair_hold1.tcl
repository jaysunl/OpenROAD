# opt_design hold fixing with clock skew
source "helpers.tcl"
suppress_message OPT 4
suppress_message OPT 8
suppress_message OPT 29

read_liberty Nangate45/Nangate45_typ.lib
read_lef Nangate45/Nangate45.lef
read_def ../../rsz/test/repair_hold1.def
create_clock -period 2 clk
set_propagated_clock clk

source Nangate45/Nangate45.rc
set_wire_rc -layer metal1
estimate_parasitics -placement

report_worst_slack -min
report_worst_slack -max

opt_design -post_cts

report_worst_slack -min
report_worst_slack -max
check_placement
