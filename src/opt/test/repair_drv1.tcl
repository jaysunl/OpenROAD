# opt_design -drv with slew and cap violations on a long net
source "helpers.tcl"
suppress_message OPT 4
suppress_message OPT 8

read_liberty Nangate45/Nangate45_typ.lib
read_lef Nangate45/Nangate45.lef
read_def repair_drv1.def
create_clock -period 2 clk

source Nangate45/Nangate45.rc
set_wire_rc -layer metal3
estimate_parasitics -placement

report_check_types -max_slew -max_cap -max_fanout -violators

opt_design -post_cts -drv

report_check_types -max_slew -max_cap -max_fanout -violators
check_placement
