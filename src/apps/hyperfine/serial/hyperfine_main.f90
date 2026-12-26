! Calculate hyperfine constants and Landé factors for selected relativistic states.
!**   ============================================================   ***
!**   Copyright (c) 1995 by P Jonsson, F A Parpia, and C F Fischer   ***
!**   ============================================================   ***
!**   All rights reserved.  No part of this software or its accom-   ***
!**   panying documentation may be reproduced, stored in a retrie-   ***
!**   val system,  or transmitted,  in any form or  by any  means,   ***
!**   electronic, mechanical,  photocopying,  recording, or other-   ***
!**   wise, without the prior written permission of the authors.     ***
!**                                                                  ***
!**                           Disclaimer                             ***
!**                           ==========                             ***
!**   The  authors make  no warranties,  express or implied,  that   ***
!**   this software or its  accompanying documentation are free of   ***
!**   error or that  they will meet your requirements for any par-   ***
!**   ticular application.  Neither this software nor its accompa-   ***
!**   nying documentation should be relied  upon for solving prob-   ***
!**   lems if an incorrect solution could result in injury or loss   ***
!**   of, or damage to, property. If you use this software or  its   ***
!**   accompanying documentation,  you do so entirely  at your own   ***
!**   risk;  the authors disclaim all liability for direct or con-   ***
!**   sequential damage.                                             ***
program hyperfine_main
    ! Module dependencies
    use terminal_output, only: startup_rule
    use, intrinsic :: iso_fortran_env, only: int64, output_unit
    use mixing_file_format, only: mixing_file
    use property_report, only: report_property_inputs, finish_property_debug, finish_property_file
    use run_report, only: terminal_report, stage_hyperfine
    use open_summary_file_interface, only: hyperfine_output_unit
    use calculation_file_units, only: summary_output_unit
    use nucleus_data_format, only: nucleus_data_filename
    use calculation_input_defaults, only: nondefault_options_flag
    use program_banners, only: hyperfine_banner, hyperfine_startup
    use run_timer, only: begin_run_timer, finish_run_timer
    use calculation_state_files, only: state_name_length, read_state_name
    use yes_no_input, only: read_yes_no

    ! Procedure interfaces
    use configure_debug_output_interface, only: configure_debug_output

    ! Module dependencies
    use machine_constants, only: initialize_machine_constants
    use physical_constants, only: initialize_physical_constants
    use nucleus_data_input, only: read_nucleus_data

    ! Procedure interfaces
    use open_summary_file_interface, only: open_summary_file

    ! Module dependencies
    use csf_basis_loader, only: load_angular_csf_basis

    ! Procedure interfaces
    use read_hyperfine_options_interface, only: read_hyperfine_options
    use read_mixing_blocks_interface, only: read_mixing_blocks
    use write_input_summary_interface, only: write_input_summary

    ! Module dependencies
    use log_factorial_table, only: initialize_log_factorial_table

    ! Procedure interfaces
    use calculate_hyperfine_matrix_elements_interface, only: calculate_hyperfine_matrix_elements
    implicit none (type, external)
    type(terminal_report) :: report
    type(mixing_file) :: mixing
    integer   :: mixing_file_kind, unused_core_subshell_count
    logical   :: use_default_settings
    logical :: read_ci_mixing
    character(state_name_length+1) :: state_name
    integer(int64) :: start_clock_count

    call begin_run_timer (start_clock_count, "HYPERFINE", log_unit=output_unit, banner=hyperfine_banner, &
        defer_rule=.true., startup=hyperfine_startup)
    write (output_unit, *) "Output files: name.(ci)hyperfine, name.(ci)hyperfine.off-diagonal"
    write (output_unit, "(a)") startup_rule

    use_default_settings = read_yes_no("Default settings? (y/n)")
    if (use_default_settings) then
        nondefault_options_flag = 0
    else
        nondefault_options_flag = 1
    end if

    call read_state_name(state_name)
    read_ci_mixing = read_yes_no("Mixing coefficients from a CI calc.? (y/n)")
    if (read_ci_mixing) then
        mixing_file_kind = 0
    else
        mixing_file_kind = 1
    end if
    call configure_debug_output("hyperfine.dbg")
    ! Initialize machine-dependent constants.
    call initialize_machine_constants
    ! Initialize physical constants.
    call initialize_physical_constants
    ! Open the diagonal and off-diagonal hyperfine reports.
    call open_summary_file (state_name, mixing_file_kind)
    ! Load the configuration state functions from the descriptor pair.
    call load_angular_csf_basis (state_name, unused_core_subshell_count)
    ! Prepare the radial grid and load the orbitals.
    call read_nucleus_data(nucleus_data_filename)
    call read_hyperfine_options (state_name)
    ! Read the selected mixing coefficients.
    call read_mixing_blocks(state_name, mixing_file_kind, mixing)
    ! Record the input settings in the calculation report.
    call write_input_summary
    ! Initialize the log-factorial table for angular algebra.
    call initialize_log_factorial_table
    ! Proceed with the HFS calculation
    call report_property_inputs(report, state_name, mixing_file_kind == 0, mixing)
    call report%stage(stage_hyperfine)
    call calculate_hyperfine_matrix_elements

    call finish_property_file(report, "Hyperfine", hyperfine_output_unit)
    call finish_property_file(report, "Off-diagonal", summary_output_unit)
    call finish_property_debug(report)
    call finish_run_timer (start_clock_count, log_unit=output_unit)
    stop
end program hyperfine_main
