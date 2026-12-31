# opt_design setup fixing on a register to register path
source "helpers.tcl"
suppress_message OPT 4
suppress_message OPT 8
suppress_message OPT 29

read_liberty Nangate45/Nangate45_typ.lib
read_lef Nangate45/Nangate45.lef
read_def ../../rsz/test/repair_setup4_flat.def
create_clock -period 0.2 clk

source Nangate45/Nangate45.rc
set_wire_rc -layer metal3
estimate_parasitics -placement

report_worst_slack -max
report_tns

opt_design -post_cts

report_worst_slack -max
report_tns
check_placement
