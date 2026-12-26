! Calculate the electronic isotope-shift factors across MPI ranks.
program isotope_mpi_main
    ! Module dependencies
    use, intrinsic :: iso_fortran_env, only: int64, real64
    use mixing_file_format, only: mixing_file
    use property_report, only: report_property_inputs, finish_property_debug, finish_property_file
    use run_report, only: terminal_report, stage_isotope, stage_input
    use calculation_file_units, only: summary_output_unit
    use open_isotope_shift_angular_cache_interface, only: published_cache_path
    use mpi_state, only: mpi_logical, mpi_success
    use nucleus_data_format, only: nucleus_data_filename
    use calculation_input_defaults, only: nondefault_options_flag
    use debug_output_settings,         only: matrix_element_screening_cutoff, angular_coefficient_debug_flag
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
    use read_mixing_blocks_interface, only: read_mixing_blocks
    use transition_basis_blocks, only: cumulative_csf_counts
    use prepare_isotope_calculation_interface, only: prepare_isotope_calculation

    ! Module dependencies
    use log_factorial_table, only: initialize_log_factorial_table

    ! Procedure interfaces
    use calculate_isotope_shifts_mpi_interface, only: calculate_isotope_shifts_mpi

    ! Module dependencies
    use mpi_shared_csf_descriptors, only: release_shared_csf
    use mpi_utilities, only: finish_mpi_application
    use program_banners, only: isotope_shift_banner, isotope_startup
    use mpi_utilities, only: start_mpi_application
    use mpi_io_errors, only: abort_input_mpi
    implicit none (type, external)
    type(terminal_report) :: report
    type(mixing_file) :: mixing
    logical :: higher_order
    integer :: command_line_status, mixing_file_kind, unused_core_subshell_count
    integer :: state_name_read_status
    integer :: mixing_level_ends(size(cumulative_csf_counts))
    integer(int64) :: start_clock_count
    logical :: use_default_settings, use_command_line_arguments
    logical :: read_ci_mixing
    character(state_name_length+1) :: state_name

    call start_mpi_application(mpi_rank, mpi_process_count, processor_name, processor_name_length, start_clock_count, &
        "ISOTOPE_MPI", "This is the MPI RIS program", &
        "nucleus.nml, descriptor Parquet/header, name.mix/name.cimix, name.wfn", &
        "name.mcdhf.isotope-shift or name.ci.isotope-shift", .true., banner=isotope_shift_banner, &
            startup=isotope_startup)

    state_name = " "
    mixing_file_kind = 1
    nondefault_options_flag = 0
    use_command_line_arguments = .false.
    matrix_element_screening_cutoff = 1.0e-10_real64

    if (mpi_rank == 0) then
        use_command_line_arguments = command_argument_count() > 0
        if (use_command_line_arguments) then
            call property_state_arguments("isotope_mpi", state_name, mixing_file_kind, command_line_status)
            if (command_line_status /= 0) nondefault_options_flag = -command_line_status
        end if
        if (.not.use_command_line_arguments .and. nondefault_options_flag == 0) then
            use_default_settings = read_yes_no("Default settings? (y/n)", abort_handler=terminal_abort)
            if (use_default_settings) then
                nondefault_options_flag = 0
            else
                nondefault_options_flag = 1
                call report%warning(stage_input, "ISOTOPE_MPI currently supports default settings only.")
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

    angular_coefficient_debug_flag = 0
    call configure_debug_output
    call initialize_machine_constants
    call initialize_physical_constants
    call load_csf_basis_mpi(state_name,unused_core_subshell_count)
    call read_mpi_nucleus_data(nucleus_data_filename)
    call prepare_isotope_calculation(state_name)
    call read_mixing_blocks(state_name, mixing_file_kind, mixing, abort_input_mpi, mixing_level_ends)
    if (mpi_rank == 0) call open_summary_file(state_name,mixing_file_kind)
    call initialize_log_factorial_table
    if (mpi_rank == 0) higher_order = read_yes_no("Compute higher order field shift electronic factors? (y/n)", &
        abort_handler=terminal_abort)
    call mpi_bcast(higher_order, 1, mpi_logical, 0, mpi_comm_world, mpi_error_code)
    if (mpi_error_code /= mpi_success) call terminal_abort()
    if (mpi_rank == 0) call report_property_inputs(report, state_name, mixing_file_kind == 0, mixing, &
        higher_order=higher_order)
    if (mpi_rank == 0) call report%stage(stage_isotope)
    call calculate_isotope_shifts_mpi(state_name, higher_order, mixing_level_ends)

    call release_shared_csf()
    if (mpi_rank == 0) then
        call finish_property_file(report, "Isotope shifts", summary_output_unit)
        call report%output("One-body cache", published_cache_path(1))
        call report%output("Two-body cache", published_cache_path(2))
        call finish_property_debug(report)
    end if
    call finish_mpi_application(mpi_rank, start_clock_count)
    stop
end program isotope_mpi_main
