! Assemble and diagonalize the relativistic CI Hamiltonian across MPI ranks.
program rci_mpi_main
    use input_error_handling, only: close_output
    use input_error_handling, only: open_required_file
    ! Module dependencies
    use solver_dimensions, only: davidson_options
    use mpi_davidson, only: read_mpi_davidson_options
    use grasp_parameters, only: max_path_length
    use block_level_selection, only: report_symmetry_blocks
    use mpi_work_paths, only: mpi_scratch_directory
    use mpi_state, only: mpi_reduce, mpi_sum, mpi_success
    use mpi_io_errors, only: fail_input_io_mpi
    use run_report, only: terminal_report
    use ci_report, only: report_ci_input, report_ci_output
    use rci_restart_records, only: restart_written
    use, intrinsic :: iso_fortran_env, only: int64, output_unit
    use nucleus_data_format, only: nucleus_data_filename
    use calculation_file_units, only: calculation_log_unit, summary_output_unit
    use calculation_input_defaults, only: nondefault_options_flag
    use rci_prerun_settings, only: prerun_stage
    use mpi_state, only: mpi_bcast, mpi_comm_world, mpi_error_code, mpi_integer, mpi_process_count, mpi_rank, processor_name, &
        processor_name_length
    use breit_table_layout, only: check_ci_integral_basis
    use hamiltonian_correction_flags, only: include_transverse_interaction
    use calculation_state_files, only: state_name_length, orbital_input_path, descriptor_input_path
    use mpi_calculation_state, only: read_mpi_state_name
    use yes_no_input, only: read_yes_no
    use mpi_io_errors, only: terminal_abort => abort_input_mpi
    use mpi_csf_block_input, only: open_csf_blocks_mpi
    use mpi_io_errors, only: abort_input_mpi
    use breit_radial_weights, only: set_breit_abort_handler

    use rci_matrix_reuse, only: parse_matrix_reuse_options, matrix_reuse_help, bind_matrix_run, seal_matrix_source, &
        save_matrix_source
    use calculation_state_files, only: rci_restart_path, ci_mixing_suffix, ci_solver_log_suffix
    use rci_matrix_reuse, only: resolve_matrix_reuse_directory
    use mpi_state, only: mpi_integer8

    ! Procedure interfaces
    use configure_ci_debug_output_interface, only: configure_ci_debug_output

    ! Module dependencies
    use machine_constants, only: initialize_machine_constants
    use physical_constants, only: initialize_physical_constants

    ! Procedure interfaces
    use open_summary_file_interface, only: open_summary_file
    use connect_ci_restart_file_interface, only: connect_ci_restart_file
    use read_ci_options_interface, only: write_ci_restart_header
    use open_mixing_output_mpi_interface, only: open_mixing_output_mpi
    use write_input_summary_interface, only: write_input_summary

    ! Module dependencies
    use log_factorial_table, only: initialize_log_factorial_table

    ! Procedure interfaces
    use solve_hamiltonian_blocks_interface, only: solve_hamiltonian_blocks
    use tabulate_breit_integrals_1_mpi_interface, only: tabulate_breit_integrals_1_mpi
    use tabulate_breit_integrals_2_mpi_interface, only: tabulate_breit_integrals_2_mpi
    use tabulate_slater_integrals_mpi_interface, only: tabulate_slater_integrals_mpi

    ! Module dependencies
    use program_banners, only: ci_solver_banner, ci_solver_mpi_startup
    use mpi_utilities, only: initialize_mpi_runtime_with_status, show_mpi_help_and_stop
    use mpi_utilities, only: finish_mpi_application
    implicit none (type, external)
    type(davidson_options) :: options
    integer, parameter :: maximum_input_symmetry_blocks = 50
    integer, parameter :: nblk=50
    integer(int64) :: matrix_generation
    integer :: updated_shards
    character(:), allocatable :: restart_template, log_path
    type(terminal_report) :: report
    logical :: source_written, settings_written
    character(:), allocatable :: restart_file_path
    integer(int64) :: start_clock_count
    integer :: core_subshell_count, max_orbital_two_j
    logical :: use_default_settings
    logical :: is_restart, help_requested
    character(state_name_length+1) :: state_name
    character(max_path_length) :: startup_directory, scratch_directory, permanent_directory
    character(:), allocatable :: state_path_prefix, nucleus_file_path, radial_file_path, descriptor_file_path
    character(len=8) :: block_labels(maximum_input_symmetry_blocks)

    call parse_matrix_reuse_options(help_requested)
    if (help_requested) call show_mpi_help_and_stop([matrix_reuse_help])

    ! Initialize MPI and set up the I/O and scratch directories.
    call initialize_mpi_runtime_with_status (mpi_rank, mpi_process_count, processor_name, processor_name_length, &
        & start_clock_count,       &
        startup_directory, permanent_directory, scratch_directory, "RCI_MPI", banner=ci_solver_banner, &
            startup=ci_solver_mpi_startup)
    call read_mpi_davidson_options(options)
    call resolve_matrix_reuse_directory(startup_directory)
    call set_breit_abort_handler(abort_input_mpi)

    ! Read the calculation options on rank 0 and broadcast them.

    if (mpi_rank == 0) then
        use_default_settings = read_yes_no("Default settings? (y/n)", abort_handler=terminal_abort)
        if (use_default_settings) then
            nondefault_options_flag = 0

        else
            nondefault_options_flag = 1

        end if
    end if
    call mpi_bcast (nondefault_options_flag,1,mpi_integer,0,mpi_comm_world,mpi_error_code)

    ! Read the state name used to resolve the input and output paths.

    state_path_prefix = ""
    nucleus_file_path = ""
    radial_file_path = ""
    descriptor_file_path = ""
    call read_mpi_state_name(state_name)
    restart_file_path = rci_restart_path(state_name, mpi_rank)
    restart_template = "<scratch>/<rank>/"//trim(state_name)//".rci.rank<rank>.restart"
    log_path = mpi_scratch_directory(startup_directory, scratch_directory, 0)//"/"//trim(state_name)//ci_solver_log_suffix
    matrix_generation = 0_int64
    if (save_matrix_source) then
        if (mpi_rank == 0) call system_clock(matrix_generation)
        call mpi_bcast(matrix_generation,1,mpi_integer8,0,mpi_comm_world,mpi_error_code)
    end if
    if (mpi_rank == 0) then
        call open_required_file(calculation_log_unit, trim(state_name)//ci_solver_log_suffix, &
            action="write", status="unknown")
        write(calculation_log_unit,"(a)") "y            ! Default settings"
        write(calculation_log_unit,"(a)") trim(state_name)
        nucleus_file_path = trim(permanent_directory)//"/"//nucleus_data_filename
        state_path_prefix = trim(permanent_directory)//"/"//trim(state_name)
        radial_file_path = orbital_input_path(state_path_prefix)
        descriptor_file_path = descriptor_input_path(state_path_prefix)
    end if

    do

        prerun_stage = 0

        ! Open the descriptor basis and restart matrix before setting up the requested eigenpairs.

        call configure_ci_debug_output
        call initialize_machine_constants
        call initialize_physical_constants
        if (mpi_rank == 0)  call open_summary_file (state_path_prefix)
        call open_csf_blocks_mpi (descriptor_file_path, core_subshell_count, block_labels)
        if (mpi_rank == 0) call report_symmetry_blocks(block_labels)
        call connect_ci_restart_file (state_name, nucleus_file_path, radial_file_path, block_labels, is_restart)
        call check_ci_integral_basis(abort_input_mpi)
        ! Validate the requested eigenpairs before writing mixing and restart records.
        call open_mixing_output_mpi (state_path_prefix, block_labels, options)
        if (.not. is_restart) call write_ci_restart_header()
        if (mpi_rank == 0) call report_ci_input(report, state_name, descriptor_file_path, radial_file_path, &
            restart_template, is_restart, block_labels)
        call bind_matrix_run(is_restart)
        if (mpi_rank == 0)  call write_input_summary
        call initialize_log_factorial_table

        ! Compute each rank’s part of the Slater integrals and assemble the shared table.

        call tabulate_slater_integrals_mpi (mpi_rank, mpi_process_count, max_orbital_two_j)

        ! Tabulate the two Breit integral groups when that interaction is enabled.
        if (include_transverse_interaction) then
            call tabulate_breit_integrals_1_mpi (mpi_rank, mpi_process_count, max_orbital_two_j)
            call tabulate_breit_integrals_2_mpi (mpi_rank, mpi_process_count, max_orbital_two_j)
        end if

        ! Proceed with the CI calculation
        if (mpi_rank == 0) write (output_unit, "(a)") "Solving Hamiltonian blocks"

        call solve_hamiltonian_blocks (block_labels, max_orbital_two_j, is_restart, options)
        if (mpi_rank == 0) call close_output(summary_output_unit, trim(state_path_prefix)//".cisum")
        call seal_matrix_source(restart_file_path, trim(state_path_prefix)//ci_mixing_suffix, mpi_rank, mpi_process_count, &
            & matrix_generation, source_written, settings_written)

        if (prerun_stage /= 1) exit
        prerun_stage = 2
    end do

    ! Warm restarts can append to a subset of the shards, including only a worker's file.
    call mpi_reduce(merge(1, 0, restart_written), updated_shards, 1, mpi_integer, mpi_sum, 0, mpi_comm_world, mpi_error_code)
    if (mpi_error_code /= mpi_success) call fail_input_io_mpi(mpi_error_code, -1, "Count written CI restart shards")
    if (mpi_rank == 0) then
        call close_output(calculation_log_unit, log_path)
        call report_ci_output(report, state_path_prefix, log_path, restart_template, updated_shards > 0, &
            source_written, settings_written)
        if (updated_shards > 0 .and. updated_shards < mpi_process_count) &
            write(output_unit, "(a,i0,a,i0)") "  Updated shards    ", updated_shards, " / ", mpi_process_count
    end if
    call finish_mpi_application (mpi_rank, start_clock_count)

    stop
end program rci_mpi_main
