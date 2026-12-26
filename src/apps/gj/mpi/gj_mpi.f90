! Calculate electronic Landé factors using MPI-distributed matrix elements.
program gj_mpi
    ! Module dependencies
    use, intrinsic :: iso_fortran_env, only: int64, real64, error_unit
    use mixing_file_format, only: mixing_file
    use property_report, only: report_property_inputs, finish_property_debug
    use run_report, only: terminal_report, stage_gj, stage_input
    use nucleus_data_format, only: nucleus_data_filename
    use calculation_input_defaults, only: nondefault_options_flag
    use mpi_state, only: mpi_bcast, mpi_character, mpi_comm_world, mpi_error_code, mpi_finalize, mpi_integer, &
        mpi_process_count, mpi_rank, processor_name, processor_name_length
    use selected_level_indices,          only: active_level_count
    use compute_gj_only_mpi_interface, only: compute_gj_only_mpi

    ! Procedure interfaces
    use read_hyperfine_options_interface, only: read_hyperfine_options
    use read_mixing_blocks_interface, only: read_mixing_blocks

    ! Module dependencies
    use calculation_state_files, only: state_name_length, read_state_name, property_state_arguments
    use yes_no_input, only: read_yes_no
    use mpi_io_errors, only: terminal_abort => abort_input_mpi
    use physical_constants, only: initialize_physical_constants
    use mpi_csf_basis_input, only: load_csf_basis_mpi
    use mpi_nucleus_input, only: read_mpi_nucleus_data

    ! Procedure interfaces
    use configure_debug_output_interface, only: configure_debug_output

    ! Module dependencies
    use machine_constants, only: initialize_machine_constants

    ! Procedure interfaces
    use write_lande_g_factors_interface, only: write_lande_g_factors

    ! Module dependencies
    use log_factorial_table, only: initialize_log_factorial_table
    use mpi_shared_csf_descriptors, only: release_shared_csf
    use mpi_utilities, only: finish_mpi_application
    use program_banners, only: g_factor_banner, g_factor_startup
    use mpi_utilities, only: start_mpi_application
    implicit none (type, external)
    type(terminal_report) :: report
    type(mixing_file) :: mixing
    integer :: storage_status
    integer :: command_line_status, mixing_file_kind, unused_core_subshell_count
    integer :: state_name_read_status
    integer(int64) :: start_clock_count
    logical :: use_default_settings, use_command_line_arguments
    logical :: read_ci_mixing
    real(real64), pointer :: diagonal_magnetic_elements(:), diagonal_anomalous_elements(:)
    character(state_name_length+1) :: state_name

    call start_mpi_application(mpi_rank, mpi_process_count, processor_name, processor_name_length, start_clock_count, &
        "GJ_MPI", "This is the MPI Lande-factor program", &
        "nucleus.nml, descriptor Parquet/header, name.mix/name.cimix, name.wfn", &
        "name.gj or name.cigj", .true., banner=g_factor_banner, startup=g_factor_startup)
    state_name = " "
    mixing_file_kind = 1
    nondefault_options_flag = 0
    use_command_line_arguments = .false.
    if (mpi_rank == 0) then
        use_command_line_arguments = command_argument_count() > 0
        if (use_command_line_arguments) then
            call property_state_arguments("gj_mpi", state_name, mixing_file_kind, command_line_status)
            if (command_line_status /= 0) nondefault_options_flag = -command_line_status
        end if
        if (.not.use_command_line_arguments .and. nondefault_options_flag == 0) then
            use_default_settings = read_yes_no("Default settings? (y/n)", abort_handler=terminal_abort)
            if (use_default_settings) then
                nondefault_options_flag = 0
            else
                nondefault_options_flag = 1
                call report%warning(stage_input, "GJ_MPI currently supports default settings only.")
            end if
        end if
        if (nondefault_options_flag == 0 .and. .not.use_command_line_arguments) then
            call read_state_name(state_name, status=state_name_read_status)
            if (state_name_read_status /= 0) then
                nondefault_options_flag = -state_name_read_status
            else
                read_ci_mixing = read_yes_no("Mixing coefficients from a CI calc.? (y/n)", abort_handler=terminal_abort)
                if (read_ci_mixing) then
                    mixing_file_kind = 0
                else
                    mixing_file_kind = 1
                end if
            end if
        end if
    end if
    call mpi_bcast(nondefault_options_flag, 1, mpi_integer, 0, mpi_comm_world, mpi_error_code)
    if (nondefault_options_flag /= 0) then
        call mpi_finalize(mpi_error_code)
        if (nondefault_options_flag == -2) stop 2
        stop
    end if
    call mpi_bcast(state_name, len(state_name), mpi_character, 0, mpi_comm_world, mpi_error_code)
    call mpi_bcast(mixing_file_kind, 1, mpi_integer, 0, mpi_comm_world, mpi_error_code)
    call configure_debug_output("gj.dbg")
    call initialize_machine_constants
    call initialize_physical_constants
    call load_csf_basis_mpi(state_name, unused_core_subshell_count)
    call read_mpi_nucleus_data(nucleus_data_filename)
    call read_hyperfine_options(state_name)
    call read_mixing_blocks(state_name, mixing_file_kind, mixing)
    call initialize_log_factorial_table
    allocate(diagonal_magnetic_elements(active_level_count), stat=storage_status)
    if (storage_status /= 0) error stop "GJ_MPI: cannot allocate diagonal_magnetic_elements"
    allocate(diagonal_anomalous_elements(active_level_count), stat=storage_status)
    if (storage_status /= 0) error stop "GJ_MPI: cannot allocate diagonal_anomalous_elements"
    if (mpi_rank == 0) call report_property_inputs(report, state_name, mixing_file_kind == 0, mixing)
    if (mpi_rank == 0) call report%stage(stage_gj)
    call compute_gj_only_mpi(diagonal_magnetic_elements, diagonal_anomalous_elements)
    if (mpi_rank == 0) call write_lande_g_factors(state_name, mixing_file_kind, diagonal_magnetic_elements, &
        diagonal_anomalous_elements, report)
    if (associated(diagonal_magnetic_elements)) then
        deallocate(diagonal_magnetic_elements)
    else
        write(error_unit,'(a)') "GJ_MPI: diagonal_magnetic_elements is not allocated"
    end if
    if (associated(diagonal_anomalous_elements)) then
        deallocate(diagonal_anomalous_elements)
    else
        write(error_unit,'(a)') "GJ_MPI: diagonal_anomalous_elements is not allocated"
    end if
    call release_shared_csf()
    if (mpi_rank == 0) then
        call finish_property_debug(report)
    end if
    call finish_mpi_application(mpi_rank, start_clock_count)
    stop
end program gj_mpi
