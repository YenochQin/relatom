! Solve the serial relativistic CI problem for a fixed set of radial orbitals.
program rci_main
    ! Module dependencies
    use, intrinsic :: iso_fortran_env, only: int64, output_unit
    use nucleus_data_format, only: nucleus_data_filename
    use calculation_file_units, only: calculation_log_unit
    use calculation_input_defaults, only: nondefault_options_flag
    use rci_prerun_settings, only: prerun_stage
    use hamiltonian_correction_flags, only: include_transverse_interaction
    use calculation_state_files, only: state_name_length, read_state_name, orbital_input_path, descriptor_input_path
    use yes_no_input, only: read_yes_no

    use rci_matrix_reuse, only: parse_matrix_reuse_options, bind_matrix_run, seal_matrix_source, save_matrix_source
    use calculation_state_files, only: rci_restart_path, ci_mixing_suffix, ci_solver_log_suffix

    ! Procedure interfaces
    use configure_ci_debug_output_interface, only: configure_ci_debug_output

    ! Module dependencies
    use machine_constants, only: initialize_machine_constants
    use physical_constants, only: initialize_physical_constants

    ! Procedure interfaces
    use open_summary_file_interface, only: open_summary_file
    use load_csf_basis_data_interface, only: load_csf_basis_data
    use connect_ci_restart_file_interface, only: connect_ci_restart_file
    use read_ci_options_interface, only: write_ci_restart_header
    use open_mixing_output_interface, only: open_mixing_output
    use write_input_summary_interface, only: write_input_summary

    ! Module dependencies
    use log_factorial_table, only: initialize_log_factorial_table

    ! Procedure interfaces
    use solve_hamiltonian_blocks_interface, only: solve_hamiltonian_blocks
    use tabulate_breit_integrals_1_interface, only: tabulate_breit_integrals_1
    use tabulate_breit_integrals_2_interface, only: tabulate_breit_integrals_2
    use tabulate_slater_integrals_interface, only: tabulate_slater_integrals

    ! Module dependencies
    use program_banners, only: ci_solver_banner, ci_solver_startup
    use run_timer, only: begin_run_timer, finish_run_timer, write_run_stage
    implicit none (type, external)
    integer, parameter :: maximum_input_symmetry_blocks = 50
    integer, parameter :: nblk=50
    integer(int64) :: matrix_generation
    character(:), allocatable :: restart_file_path
    integer(int64) :: start_clock_count
    integer :: mpi_rank, mpi_process_count, core_subshell_count, integral_count, max_orbital_two_j
    logical :: use_default_settings
    logical :: is_restart
    character(state_name_length+1) :: state_name
    character(len=128) :: nucleus_file_path
    character(len=8) :: block_labels(maximum_input_symmetry_blocks)

    call parse_matrix_reuse_options()
    call begin_run_timer (start_clock_count, "RCI", banner=ci_solver_banner, startup=ci_solver_startup)
    prerun_stage = 0
    mpi_rank = 0
    mpi_process_count = 1

    write(output_unit,*) "Outputfiles: name.cimix, name.cisum, name"//ci_solver_log_suffix
    write(output_unit,*)

    ! Read the default settings and restart choices.
    use_default_settings = read_yes_no("Default settings? (y/n)")
    if (use_default_settings) then
        nondefault_options_flag = 0
    else
        nondefault_options_flag = 1
    end if
    ! Read the state name used to resolve the input and output paths.
    call read_state_name(state_name)
    restart_file_path = rci_restart_path(state_name)
    matrix_generation = 0_int64
    if (save_matrix_source) then
        if (mpi_rank == 0) call system_clock(matrix_generation)
    end if

    ! Now the name of the state is known, open the log file

    open(newunit=calculation_log_unit, file=trim(state_name)//ci_solver_log_suffix,status="unknown")
    write(calculation_log_unit,"(a)") "y            ! Default settings"
    write(calculation_log_unit,"(a)") trim(state_name)

    ! Use the default nuclear input file.

    nucleus_file_path = nucleus_data_filename

    do

        call configure_ci_debug_output
        ! Initialize machine-dependent constants.
        call initialize_machine_constants
        ! Initialize physical constants.
        call initialize_physical_constants
        ! Open summary file
        call open_summary_file (state_name)

        call write_run_stage("Input")
        write (output_unit, "(2x,a)") "Basis descriptor  "//descriptor_input_path(state_name)
        call load_csf_basis_data (descriptor_input_path(state_name), core_subshell_count, maximum_input_symmetry_blocks, &
            & block_labels)
        ! Set up the state-specific restart file; determine if this is a restart.
        call connect_ci_restart_file (state_name, nucleus_file_path, orbital_input_path(state_name), block_labels, is_restart)
        ! Validate the requested eigenpairs before writing mixing and restart records.
        if (is_restart) write (output_unit, "(2x,a)") "Restart state     "//restart_file_path
        call open_mixing_output (state_name, block_labels)
        if (.not. is_restart) call write_ci_restart_header()
        call write_run_stage("Configuration interaction")
        call bind_matrix_run(restart_file_path, is_restart)
        ! Record the input settings in the calculation report.
        write (output_unit, *) "Calling write_input_summary..."
        call write_input_summary
        ! Initialize the log-factorial table for angular algebra.
        write (output_unit, *) "Calling initialize_log_factorial_table..."
        call initialize_log_factorial_table
        ! Calculate all the needed Rk integrals
        write (output_unit, *) "Calling tabulate_slater_integrals..."
        call tabulate_slater_integrals (mpi_rank, mpi_process_count, integral_count, max_orbital_two_j)
        ! Tabulate the two Breit integral groups when that interaction is enabled.
        if (include_transverse_interaction) then
            write (output_unit, *)  "Calling tabulate_breit_integrals_1..."
            call tabulate_breit_integrals_1 (mpi_rank, mpi_process_count, integral_count, max_orbital_two_j)
            write (output_unit, *)  "Calling tabulate_breit_integrals_2..."
            call tabulate_breit_integrals_2 (mpi_rank, mpi_process_count, integral_count, max_orbital_two_j)
        end if
        ! Proceed with the CI calculation
        write (output_unit, *) "Calling solve_hamiltonian_blocks..."

        call solve_hamiltonian_blocks (core_subshell_count, max_orbital_two_j)
        call write_run_stage("Output")
        call seal_matrix_source(restart_file_path, trim(state_name)//ci_mixing_suffix, mpi_rank, mpi_process_count, &
            & matrix_generation)

        if (prerun_stage /= 1) exit
        prerun_stage = 2
    end do

    if (mpi_rank == 0) then
        write (output_unit, *)
        write (output_unit, *)
        write (output_unit, *) "Finish time, Statistics"
        write (output_unit, *)
    end if
    close(calculation_log_unit)
    call finish_run_timer (start_clock_count, "RCI")
    stop
end program rci_main
