! Calculate the electronic mass-shift and field-shift factors used in isotope shifts.
program isotope_main
    !  Module dependencies
    use, intrinsic :: iso_fortran_env, only: int64, real64, output_unit
    use calculation_state_files, only: report_state_inputs, isotope_shift_report_path
    use terminal_output, only: write_line
    use run_timer, only: write_run_stage
    use nucleus_data_format, only: nucleus_data_filename
    use calculation_input_defaults, only: nondefault_options_flag
    use program_banners, only: isotope_shift_banner, isotope_startup
    use run_timer, only: begin_run_timer, finish_run_timer
    use debug_output_settings,         only: matrix_element_screening_cutoff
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
    use read_mixing_blocks_interface, only: read_mixing_blocks

    ! Module dependencies
    use log_factorial_table, only: initialize_log_factorial_table

    ! Procedure interfaces
    use calculate_isotope_shifts_interface, only: calculate_isotope_shifts
    use prepare_isotope_calculation_interface, only: prepare_isotope_calculation
    implicit none (type, external)
    logical   :: use_default_settings
    logical :: read_ci_mixing
    character(state_name_length+1) :: state_name
    integer :: mixing_file_kind, unused_core_subshell_count
    integer(int64) :: start_clock_count

    call begin_run_timer (start_clock_count, "isotope_main", log_unit=output_unit, banner=isotope_shift_banner, &
        startup=isotope_startup)
    ! Matrix elements smaller than CUTOFF are not accumulated
    matrix_element_screening_cutoff = 1.0e-10_real64
    use_default_settings = read_yes_no("Default settings? (y/n)")
    if (use_default_settings) then
        nondefault_options_flag = 0
    else
        nondefault_options_flag = 1
    end if

    call read_state_name(state_name)
    write (output_unit, *)

    read_ci_mixing = read_yes_no("Mixing coefficients from a CI calc.? (y/n)")
    if (read_ci_mixing) then
        mixing_file_kind = 0
    else
        mixing_file_kind = 1
    end if
    write (output_unit, *)

    call configure_debug_output
    ! Initialize machine-dependent constants.
    call initialize_machine_constants
    ! Initialize physical constants.
    call initialize_physical_constants
    ! Load the configuration state functions from the descriptor pair.
    call report_state_inputs(state_name, mixing_file_kind == 0, output_unit)
    call load_angular_csf_basis(state_name,unused_core_subshell_count)
    ! Prepare the radial grid and load the orbitals.
    call read_nucleus_data(nucleus_data_filename)
    call prepare_isotope_calculation(state_name)
    ! Read the selected mixing coefficients.

    call read_mixing_blocks(state_name,mixing_file_kind)
    call open_summary_file(state_name,mixing_file_kind)
    ! Record the input settings in the calculation report.
    !
    ! Initialize the log-factorial table for angular algebra.
    call initialize_log_factorial_table
    ! Proceed with the RIS calculation
    call write_run_stage("Isotope shifts", output_unit)
    call calculate_isotope_shifts(state_name)

    call write_run_stage("Output")
    call write_line(output_unit, "  Isotope shifts    "//isotope_shift_report_path(state_name, mixing_file_kind == 0))
    call finish_run_timer (start_clock_count, log_unit=output_unit)
    stop
end  program isotope_main
