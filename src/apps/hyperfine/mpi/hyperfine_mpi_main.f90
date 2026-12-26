! Calculate hyperfine and magnetic matrix elements across MPI ranks.
program hyperfine_mpi_main
    ! Module dependencies
    use, intrinsic :: iso_fortran_env, only: output_unit
    use, intrinsic :: iso_fortran_env, only: int64, real64
    use mixing_file_format, only: mixing_file
    use property_report, only: report_property_inputs, finish_property_debug, finish_property_file
    use run_report, only: terminal_report, stage_hyperfine, stage_input
    use open_summary_file_interface, only: hyperfine_output_unit
    use calculation_file_units, only: summary_output_unit
    use nucleus_data_format, only: nucleus_data_filename
    use calculation_input_defaults, only: nondefault_options_flag
    use mpi_state, only: mpi_bcast, mpi_character, mpi_comm_world, mpi_error_code, mpi_finalize, mpi_integer, &
        mpi_process_count, mpi_rank, processor_name, processor_name_length
    use calculation_state_files, only: state_name_length, read_state_name, property_state_arguments
    use yes_no_input, only: read_yes_no
    use mpi_io_errors, only: terminal_abort => abort_input_mpi

    ! Procedure interfaces
    use configure_debug_output_interface, only: configure_debug_output

    ! Module dependencies
    use machine_constants, only: initialize_machine_constants
    use physical_constants, only: initialize_physical_constants

    ! Procedure interfaces
    use open_summary_file_interface, only: open_summary_file

    ! Module dependencies
    use mpi_csf_basis_input, only: load_csf_basis_mpi
    use mpi_nucleus_input, only: read_mpi_nucleus_data

    ! Procedure interfaces
    use read_hyperfine_options_interface, only: read_hyperfine_options
    use read_mixing_blocks_interface, only: read_mixing_blocks
    use write_input_summary_interface, only: write_input_summary

    ! Module dependencies
    use log_factorial_table, only: initialize_log_factorial_table

    ! Procedure interfaces
    use hyperfine_matrix_mpi, only: calculate_hyperfine_matrix_elements_mpi

    ! Module dependencies
    use mpi_utilities, only: reduce_mpi_real_max_to_root
    use mpi_shared_csf_descriptors, only: release_shared_csf
    use mpi_utilities, only: finish_mpi_application
    use program_banners, only: hyperfine_banner, hyperfine_startup
    use mpi_utilities, only: start_mpi_application
    implicit none (type, external)
    type(terminal_report) :: report
    type(mixing_file) :: mixing
    integer :: command_line_status, mixing_file_kind, unused_core_subshell_count
    integer :: state_name_read_status
    integer(int64) :: start_clock_count
    integer :: stage_start_clock_count, stage_finish_clock_count, clock_tick_rate, maximum_clock_count
    logical :: use_default_settings, use_command_line_arguments
    logical :: read_ci_mixing
    real(real64) :: basis_loading_seconds, hyperfine_option_input_seconds, mixing_input_seconds, hyperfine_matrix_element_seconds
    real(real64) :: stage_seconds_max_buffer(1)
    character(state_name_length+1) :: state_name

    call start_mpi_application(mpi_rank, mpi_process_count, processor_name, processor_name_length, start_clock_count, &
        "HYPERFINE_MPI", "This is the MPI hyperfine structure program", &
        "nucleus.nml, descriptor Parquet/header, name.mix/name.cimix, name.wfn", &
        "name.(ci)hyperfine, name.(ci)hyperfine.off-diagonal", .true., banner=hyperfine_banner, &
            startup=hyperfine_startup)
    state_name = " "
    mixing_file_kind = 1
    nondefault_options_flag = 0
    use_command_line_arguments = .false.
    if (mpi_rank == 0) then
        use_command_line_arguments = command_argument_count() > 0
        if (use_command_line_arguments) then
            call property_state_arguments("hyperfine_mpi", state_name, mixing_file_kind, command_line_status)
            if (command_line_status /= 0) nondefault_options_flag = -command_line_status
        end if
        if (.not.use_command_line_arguments .and. nondefault_options_flag == 0) then
            use_default_settings = read_yes_no("Default settings? (y/n)", abort_handler=terminal_abort)
            if (use_default_settings) then
                nondefault_options_flag = 0
            else
                nondefault_options_flag = 1
                call report%warning(stage_input, "HYPERFINE_MPI currently supports default settings only.")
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
    call configure_debug_output("hyperfine.dbg")
    call initialize_machine_constants
    call initialize_physical_constants
    if (mpi_rank == 0) call open_summary_file(state_name, mixing_file_kind)
    call system_clock(stage_start_clock_count, clock_tick_rate, maximum_clock_count)
    call load_csf_basis_mpi(state_name, unused_core_subshell_count)
    call system_clock(stage_finish_clock_count, clock_tick_rate, maximum_clock_count)
    basis_loading_seconds = real(stage_finish_clock_count - stage_start_clock_count, kind=real64) / real(clock_tick_rate, &
        kind=real64)
    stage_seconds_max_buffer(1) = basis_loading_seconds
    call reduce_mpi_real_max_to_root(stage_seconds_max_buffer, 1)
    if (mpi_rank == 0) basis_loading_seconds = stage_seconds_max_buffer(1)
    call system_clock(stage_start_clock_count, clock_tick_rate, maximum_clock_count)
    call read_mpi_nucleus_data(nucleus_data_filename)
    call read_hyperfine_options(state_name)
    call system_clock(stage_finish_clock_count, clock_tick_rate, maximum_clock_count)
    hyperfine_option_input_seconds = real(stage_finish_clock_count - stage_start_clock_count, kind=real64) / real(clock_tick_rate, &
        kind=real64)
    stage_seconds_max_buffer(1) = hyperfine_option_input_seconds
    call reduce_mpi_real_max_to_root(stage_seconds_max_buffer, 1)
    if (mpi_rank == 0) hyperfine_option_input_seconds = stage_seconds_max_buffer(1)
    call system_clock(stage_start_clock_count, clock_tick_rate, maximum_clock_count)
    call read_mixing_blocks(state_name, mixing_file_kind, mixing)
    call system_clock(stage_finish_clock_count, clock_tick_rate, maximum_clock_count)
    mixing_input_seconds = real(stage_finish_clock_count - stage_start_clock_count, kind=real64) / real(clock_tick_rate, &
        kind=real64)
    stage_seconds_max_buffer(1) = mixing_input_seconds
    call reduce_mpi_real_max_to_root(stage_seconds_max_buffer, 1)
    if (mpi_rank == 0) mixing_input_seconds = stage_seconds_max_buffer(1)
    if (mpi_rank == 0) call write_input_summary
    call initialize_log_factorial_table
    call system_clock(stage_start_clock_count, clock_tick_rate, maximum_clock_count)
    if (mpi_rank == 0) call report_property_inputs(report, state_name, mixing_file_kind == 0, mixing)
    if (mpi_rank == 0) call report%stage(stage_hyperfine)
    call calculate_hyperfine_matrix_elements_mpi
    call system_clock(stage_finish_clock_count, clock_tick_rate, maximum_clock_count)
    hyperfine_matrix_element_seconds = real(stage_finish_clock_count - stage_start_clock_count, kind=real64) &
        / real(clock_tick_rate, kind=real64)
    stage_seconds_max_buffer(1) = hyperfine_matrix_element_seconds
    call reduce_mpi_real_max_to_root(stage_seconds_max_buffer, 1)
    if (mpi_rank == 0) hyperfine_matrix_element_seconds = stage_seconds_max_buffer(1)
    if (mpi_rank == 0) then
        write (output_unit, "(A, F10.3, A)") "HYPERFINE_MPI setcsla wall time  (max rank): ", &
            basis_loading_seconds, " s"
        write (output_unit, "(A, F10.3, A)") "HYPERFINE_MPI gethfd wall time   (max rank): ", &
            hyperfine_option_input_seconds, " s"
        write (output_unit, "(A, F10.3, A)") "HYPERFINE_MPI getmix wall time   (max rank): ", &
            mixing_input_seconds, " s"
        write (output_unit, "(A, F10.3, A)") "HYPERFINE_MPI hfsgg wall time    (max rank): ", &
            hyperfine_matrix_element_seconds, " s"
    end if
    call release_shared_csf()
    if (mpi_rank == 0) then
        call finish_property_file(report, "Hyperfine", hyperfine_output_unit)
        call finish_property_file(report, "Off-diagonal", summary_output_unit)
        call finish_property_debug(report)
    end if
    call finish_mpi_application(mpi_rank, start_clock_count)
    stop
end program hyperfine_mpi_main
