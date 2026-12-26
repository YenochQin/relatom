! Calculate electronic Landé factors and anomalous magnetic moment corrections for selected levels.
program gj
    ! Module dependencies
    use terminal_output, only: startup_rule
    use, intrinsic :: iso_fortran_env, only: int64, real64, error_unit, output_unit
    use mixing_file_format, only: mixing_file
    use property_report, only: report_property_inputs, finish_property_debug
    use run_report, only: terminal_report, stage_gj
    use nucleus_data_format, only: nucleus_data_filename
    use calculation_input_defaults, only: nondefault_options_flag
    use program_banners, only: g_factor_banner, g_factor_startup
    use run_timer, only: begin_run_timer, finish_run_timer
    use selected_level_indices,          only: active_level_count
    use compute_gj_only_interface, only: compute_gj_only

    ! Procedure interfaces
    use read_hyperfine_options_interface, only: read_hyperfine_options
    use read_mixing_blocks_interface, only: read_mixing_blocks

    ! Module dependencies
    use calculation_state_files, only: state_name_length, read_state_name
    use yes_no_input, only: read_yes_no
    use physical_constants, only: initialize_physical_constants
    use nucleus_data_input, only: read_nucleus_data
    use csf_basis_loader, only: load_angular_csf_basis

    ! Procedure interfaces
    use configure_debug_output_interface, only: configure_debug_output

    ! Module dependencies
    use machine_constants, only: initialize_machine_constants

    ! Procedure interfaces
    use write_lande_g_factors_interface, only: write_lande_g_factors

    ! Module dependencies
    use log_factorial_table, only: initialize_log_factorial_table
    implicit none (type, external)
    type(terminal_report) :: report
    type(mixing_file) :: mixing
    integer :: storage_status
    integer :: mixing_file_kind, unused_core_subshell_count
    logical :: use_default_settings
    logical :: read_ci_mixing
    real(real64), pointer :: diagonal_magnetic_elements(:), diagonal_anomalous_elements(:)
    character(state_name_length+1) :: state_name
    integer(int64) :: start_clock_count

    call begin_run_timer (start_clock_count, "GJ", log_unit=output_unit, banner=g_factor_banner, &
        defer_rule=.true., startup=g_factor_startup)
    write (output_unit, *) "Output files: name.gj or name.cigj"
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
    call configure_debug_output("gj.dbg")
    call initialize_machine_constants
    call initialize_physical_constants
    call load_angular_csf_basis(state_name, unused_core_subshell_count)
    call read_nucleus_data(nucleus_data_filename)
    call read_hyperfine_options(state_name)
    call read_mixing_blocks(state_name, mixing_file_kind, mixing)
    call initialize_log_factorial_table
    allocate(diagonal_magnetic_elements(active_level_count), stat=storage_status)
    if (storage_status /= 0) error stop "GJ: cannot allocate diagonal_magnetic_elements"
    allocate(diagonal_anomalous_elements(active_level_count), stat=storage_status)
    if (storage_status /= 0) error stop "GJ: cannot allocate diagonal_anomalous_elements"
    call report_property_inputs(report, state_name, mixing_file_kind == 0, mixing)
    call report%stage(stage_gj)
    call compute_gj_only(diagonal_magnetic_elements, diagonal_anomalous_elements)
    call write_lande_g_factors(state_name, mixing_file_kind, diagonal_magnetic_elements, &
        diagonal_anomalous_elements, report)
    if (associated(diagonal_magnetic_elements)) then
        deallocate(diagonal_magnetic_elements)
    else
        write(error_unit,'(a)') "GJ: diagonal_magnetic_elements is not allocated"
    end if
    if (associated(diagonal_anomalous_elements)) then
        deallocate(diagonal_anomalous_elements)
    else
        write(error_unit,'(a)') "GJ: diagonal_anomalous_elements is not allocated"
    end if
    call finish_property_debug(report)
    call finish_run_timer (start_clock_count, log_unit=output_unit)
    stop
end program gj
