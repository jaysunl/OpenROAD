# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026, The OpenROAD Authors

sta::define_cmd_args "opt_design" {-post_cts [-drv] [-gpu]\
                                   [-setup_moves {size swap buffer move}]\
                                   [-max_iterations count]\
                                   [-verbose]}

proc opt_design { args } {
  set command [string trim "opt_design $args"]
  sta::parse_key_args "opt_design" args \
    keys {-max_iterations -setup_moves} \
    flags {-post_cts -drv -gpu -verbose}
  sta::check_argc_eq0 "opt_design" $args

  if { ![info exists flags(-post_cts)] } {
    utl::error OPT 25 "opt_design requires -post_cts."
  }

  set max_iterations 0
  if { [info exists keys(-max_iterations)] } {
    sta::check_positive_integer "-max_iterations" $keys(-max_iterations)
    set max_iterations $keys(-max_iterations)
  }

  # Pin swaps slow down formal equivalence checks, so they are off by default.
  set moves {size buffer move}
  if { [info exists keys(-setup_moves)] } {
    set moves $keys(-setup_moves)
    foreach move $moves {
      if { $move ni {size swap buffer move} } {
        utl::error OPT 27 "-setup_moves must be size, swap, buffer or move."
      }
    }
  }

  opt::run_cmd $command "post_cts" [info exists flags(-drv)] \
    [expr {"size" in $moves}] [expr {"swap" in $moves}] \
    [expr {"buffer" in $moves}] [expr {"move" in $moves}] \
    [info exists flags(-gpu)] $max_iterations [info exists flags(-verbose)]
}

proc set_dont_use_cmd { cmd cmd_args dont_use } {
  sta::check_argc_eq1 $cmd $cmd_args
  foreach lib_cell [sta::get_lib_cells_arg $cmd [lindex $cmd_args 0] sta::sta_warn] {
    rsz::set_dont_use $lib_cell $dont_use
    opt::set_dont_use $lib_cell $dont_use
  }
}

proc reset_dont_use { args } {
  sta::parse_key_args "reset_dont_use" args keys {} flags {}
  rsz::reset_dont_use
  opt::reset_dont_use
}
