sta::define_cmd_args "clock_opt_design" {}

proc clock_opt_design { args } {
  sta::parse_key_args "clock_opt_design" args keys {} flags {}
  sta::check_argc_eq0 "clock_opt_design" $args
  cod::run_cmd
}