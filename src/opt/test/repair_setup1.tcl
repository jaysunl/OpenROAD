# opt_design setup fixing on a register to register path
source "helpers.tcl"
suppress_message OPT 4
suppress_message OPT 8
suppress_message OPT 29

read_liberty Nangate45/Nangate45_typ.lib
read_lef Nangate45/Nangate45.lef
read_def repair_setup1.def
create_clock -period 0.24 clk
set_input_delay -clock clk 0 {in1 in2}

source Nangate45/Nangate45.rc
set_wire_rc -layer metal3
estimate_parasitics -placement

report_worst_slack -max
report_tns

opt_design -post_cts

report_worst_slack -max
report_tns
check_placement
