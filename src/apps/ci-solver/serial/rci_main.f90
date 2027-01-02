! Solve the serial relativistic CI problem for a fixed set of radial orbitals.
program rci_main
    use application_config, only: cfg_text, load_config, cfg_flag
    use input_error_handling, only: close_output
    ! Module dependencies
    use solver_dimensions, only: davidson_options, read_davidson_options
    use block_level_selection, only: report_symmetry_blocks
    use terminal_output, only: startup_rule
    use run_report, only: terminal_report
    use ci_cache_io, only: ci_batch_commit,ci_stage
    use ci_shared, only: start_shared, publish_shared
    use breit_power_config, only: breit_power_limit, breit_bessel_limit
    use breit_kernel_cache, only: prepare_kernel_cache
    use orbital_csf_basis, only: orbital_count
    use breit_radial_powers, only: prepare_breit_powers
    use ci_radial_cache, only: find_tables,install_tables,restore_local
    use ci_config, only: resolve_ci_mass
    use prepare_correction_integral_tables_interface, only: reset_ci_tables, prepare_ci_contraction
    use ci_report, only: report_ci_input, report_ci_output
    use rci_restart_records, only: restart_written
    use, intrinsic :: iso_fortran_env, only: int64, output_unit, real64
    use nucleus_data_format, only: nucleus_data_filename
    use calculation_file_units, only: summary_output_unit
    use calculation_input_defaults, only: nondefault_options_flag
    use rci_prerun_settings, only: prerun_stage
    use breit_table_layout, only: check_ci_integral_basis
    use hamiltonian_correction_flags, only: include_transverse_interaction
    use calculation_state_files, only: state_name_length, orbital_input_path, descriptor_input_path

    use rci_matrix_reuse, only: read_matrix_reuse_options, bind_matrix_run, seal_matrix_source, &
        save_matrix_source
    use calculation_state_files, only: rci_restart_path, ci_mixing_suffix

    ! Procedure interfaces

    ! Module dependencies
    use machine_constants, only: initialize_machine_constants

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
    use run_timer, only: begin_run_timer, finish_run_timer
    implicit none (type, external)
    type(davidson_options) :: options
    integer, parameter :: maximum_input_symmetry_blocks = 50
    real(real64) :: inverse_nuclear_mass
    integer(int64) :: matrix_generation
    type(terminal_report) :: report
    logical :: source_written, settings_written
    character(:), allocatable :: restart_file_path
    integer(int64) :: start_clock_count
    integer :: mpi_rank, mpi_process_count, core_subshell_count, integral_count, max_orbital_two_j
    logical :: use_default_settings
    logical :: table_hits(0:2)
    logical :: is_restart
    character(state_name_length+1) :: state_name
    character(len(nucleus_data_filename)) :: nucleus_file_path
    character(len=8) :: block_labels(maximum_input_symmetry_blocks)

    call load_config("ci-solver")
    call read_matrix_reuse_options()
    call begin_run_timer (start_clock_count, "RCI", banner=ci_solver_banner, defer_rule=.true., &
        startup=ci_solver_startup)
    prerun_stage = 0
    mpi_rank = 0
    mpi_process_count = 1
    call read_davidson_options(options)

    write(output_unit,*) "Output files: name.cimix, name.cisum"
    write (output_unit, "(a)") startup_rule
    write(output_unit,*)

    ! Read the default settings and restart choices.
    use_default_settings = cfg_flag("default_settings",.true.)
    if (use_default_settings) then
        nondefault_options_flag = 0
    else
        nondefault_options_flag = 1
    end if
    ! Read the state name used to resolve the input and output paths.
    state_name = cfg_text("conf")
    restart_file_path = rci_restart_path(state_name)
    matrix_generation = 0_int64
    if (save_matrix_source) then
        if (mpi_rank == 0) call system_clock(matrix_generation)
    end if

    ! Use the default nuclear input file.

    nucleus_file_path = nucleus_data_filename

    do

        ! Initialize machine-dependent constants.
        call initialize_machine_constants
        ! Open summary file
        call open_summary_file (state_name)

        call load_csf_basis_data (descriptor_input_path(state_name), core_subshell_count, maximum_input_symmetry_blocks, &
            & block_labels)
        ! Set up the state-specific restart file; determine if this is a restart.
        call report_symmetry_blocks(block_labels)
        call connect_ci_restart_file (state_name, nucleus_file_path, orbital_input_path(state_name), is_restart)
        call resolve_ci_mass(is_restart,inverse_nuclear_mass)
        call check_ci_integral_basis()
        ! Validate the requested eigenpairs before writing mixing and restart records.
        call open_mixing_output (state_name, block_labels, options)
        if (.not. is_restart) call write_ci_restart_header()
        call report_ci_input(report,is_restart)
        call reset_ci_tables()
        call bind_matrix_run(is_restart)
        call ci_stage(1,mpi_rank)
        call start_shared(".",".",state_name,mpi_rank,mpi_process_count,is_restart)
        ! Record the input settings in the calculation report.
        call write_input_summary
        ! Initialize the log-factorial table for angular algebra.
        call initialize_log_factorial_table
        ! Calculate all the needed Rk integrals
        call ci_stage(2,mpi_rank)
        call find_tables(table_hits)
        call ci_stage(3,mpi_rank)
        call install_tables(table_hits,max_orbital_two_j)
        call ci_stage(4,mpi_rank)
        ! Table coverage is now common. Only missing groups need temporary powers.
        if (breit_power_limit > 0) call prepare_breit_powers(include_transverse_interaction, &
            table_hits(1:2),breit_power_limit)
        if (breit_bessel_limit > 0) call prepare_kernel_cache(include_transverse_interaction, &
            table_hits(1:2),orbital_count,breit_bessel_limit)
        if (.not.table_hits(0)) &
            call tabulate_slater_integrals (mpi_rank, mpi_process_count, integral_count, max_orbital_two_j)
        ! Tabulate the two Breit integral groups when that interaction is enabled.
        if (include_transverse_interaction) then
            if (.not.table_hits(1)) &
            call tabulate_breit_integrals_1 (mpi_rank, mpi_process_count, integral_count, max_orbital_two_j)
            if (.not.table_hits(2)) &
            call tabulate_breit_integrals_2 (mpi_rank, mpi_process_count, integral_count, max_orbital_two_j)
        end if
        call prepare_ci_contraction()
        call ci_stage(5,mpi_rank)
        call restore_local()
        call ci_stage(10,mpi_rank)
        ! Proceed with the CI calculation
        write (output_unit, "(a)") "Solving Hamiltonian blocks"

        call solve_hamiltonian_blocks (block_labels, inverse_nuclear_mass, options)
        call close_output(summary_output_unit, trim(state_name)//".cisum")
        call ci_stage(9,mpi_rank)
        call publish_shared()
        call ci_batch_commit()
        call ci_stage(0,mpi_rank)
        call seal_matrix_source(restart_file_path, trim(state_name)//ci_mixing_suffix, mpi_rank, mpi_process_count, &
            & matrix_generation, source_written, settings_written)

        if (prerun_stage /= 1) exit
        prerun_stage = 2
    end do

    call report_ci_output(report, state_name, restart_file_path, &
        restart_written, source_written, settings_written)
    call finish_run_timer (start_clock_count)
    stop
end program rci_main
