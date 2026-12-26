! Calculate the electronic mass-shift and field-shift factors used in isotope shifts.
program isotope_main
    !  Module dependencies
    use, intrinsic :: iso_fortran_env, only: int64, real64, output_unit
    use mixing_file_format, only: mixing_file
    use property_report, only: report_property_inputs, finish_property_debug, finish_property_file
    use run_report, only: terminal_report, stage_isotope
    use calculation_file_units, only: summary_output_unit
    use open_isotope_shift_angular_cache_interface, only: published_cache_path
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
    type(terminal_report) :: report
    type(mixing_file) :: mixing
    logical :: higher_order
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

    read_ci_mixing = read_yes_no("Mixing coefficients from a CI calc.? (y/n)")
    if (read_ci_mixing) then
        mixing_file_kind = 0
    else
        mixing_file_kind = 1
    end if

    call configure_debug_output
    ! Initialize machine-dependent constants.
    call initialize_machine_constants
    ! Initialize physical constants.
    call initialize_physical_constants
    ! Load the configuration state functions from the descriptor pair.
    call load_angular_csf_basis(state_name,unused_core_subshell_count)
    ! Prepare the radial grid and load the orbitals.
    call read_nucleus_data(nucleus_data_filename)
    call prepare_isotope_calculation(state_name)
    ! Read the selected mixing coefficients.

    call read_mixing_blocks(state_name, mixing_file_kind, mixing)
    call open_summary_file(state_name,mixing_file_kind)
    ! Initialize the log-factorial table for angular algebra.
    call initialize_log_factorial_table
    ! Proceed with the RIS calculation
    higher_order = read_yes_no("Compute higher order field shift electronic factors? (y/n)")
    call report_property_inputs(report, state_name, mixing_file_kind == 0, mixing, &
        higher_order=higher_order)
    call report%stage(stage_isotope)
    call calculate_isotope_shifts(state_name, higher_order)

    call finish_property_file(report, "Isotope shifts", summary_output_unit)
    call report%output("One-body cache", published_cache_path(1))
    call report%output("Two-body cache", published_cache_path(2))
    call finish_property_debug(report)
    call finish_run_timer (start_clock_count, log_unit=output_unit)
    stop
end  program isotope_main
