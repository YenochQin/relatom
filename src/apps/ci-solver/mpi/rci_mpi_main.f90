! Assemble and diagonalize the relativistic CI Hamiltonian across MPI ranks.
program rci_mpi_main
    use application_config, only: cfg_text, cfg_flag
    use input_error_handling, only: close_output
    ! Module dependencies
    use solver_dimensions, only: davidson_options
    use solver_dimensions, only: read_davidson_options
    use grasp_parameters, only: max_path_length
    use block_level_selection, only: report_symmetry_blocks
    use mpi_state, only: mpi_reduce, mpi_sum, mpi_success
    use mpi_io_errors, only: fail_input_io_mpi
    use run_report, only: terminal_report
    use ci_cache_io, only: ci_batch_commit,ci_stage
    use ci_shared, only: start_shared, publish_shared, discard_catalog
    use breit_power_config, only: breit_power_limit, breit_bessel_limit
    use breit_kernel_cache, only: prepare_kernel_cache
    use orbital_csf_basis, only: orbital_count
    use breit_radial_powers, only: prepare_breit_powers
    use mpi_radial_grid_factors, only: agree_radial_capacity
    use ci_radial_cache, only: find_tables,install_tables,restore_local
    use ci_cache_io, only: ci_angular_identity,ci_discard_angular,ci_catalog_identity
    use ci_config, only: resolve_ci_mass
    use prepare_correction_integral_tables_interface, only: reset_ci_tables, prepare_ci_contraction
    use ci_report, only: report_ci_input, report_ci_output
    use rci_restart_records, only: restart_written
    use, intrinsic :: iso_fortran_env, only: int64, output_unit, real64
    use nucleus_data_format, only: nucleus_data_filename
    use calculation_file_units, only: summary_output_unit
    use calculation_input_defaults, only: nondefault_options_flag
    use rci_prerun_settings, only: prerun_stage
    use mpi_state, only: mpi_bcast, mpi_comm_world, mpi_error_code, mpi_integer, mpi_process_count, mpi_rank, processor_name, &
        processor_name_length
    use breit_table_layout, only: check_ci_integral_basis
    use hamiltonian_correction_flags, only: include_transverse_interaction
    use calculation_state_files, only: state_name_length, orbital_input_path, descriptor_input_path
    use mpi_csf_block_input, only: open_csf_blocks_mpi
    use mpi_io_errors, only: abort_input_mpi
    use breit_radial_weights, only: set_breit_abort_handler

    use rci_matrix_reuse, only: read_matrix_reuse_options, bind_matrix_run, seal_matrix_source, &
        save_matrix_source
    use calculation_state_files, only: rci_restart_path, ci_mixing_suffix
    use rci_matrix_reuse, only: resolve_matrix_reuse_directory
    use mpi_f08, only: mpi_barrier
    use mpi_state, only: mpi_integer8,mpi_allreduce,mpi_logical,mpi_land,mpi_in_place

    ! Procedure interfaces

    ! Module dependencies
    use machine_constants, only: initialize_machine_constants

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
    use mpi_utilities, only: initialize_mpi_runtime_with_status
    use mpi_utilities, only: finish_mpi_application
    implicit none (type, external)
    type(davidson_options) :: options
    integer, parameter :: maximum_input_symmetry_blocks = 50
    real(real64) :: inverse_nuclear_mass
    integer(int64) :: source_id(4),root_id(4)
    logical :: agree_source
    integer(int64) :: matrix_generation
    integer :: updated_shards
    character(:), allocatable :: restart_template
    type(terminal_report) :: report
    logical :: source_written, settings_written
    character(:), allocatable :: restart_file_path
    integer(int64) :: start_clock_count
    integer :: core_subshell_count, max_orbital_two_j
    logical :: use_default_settings
    logical :: table_hits(0:2)
    logical :: is_restart
    character(state_name_length+1) :: state_name
    character(max_path_length) :: startup_directory, scratch_directory, permanent_directory
    character(:), allocatable :: state_path_prefix, nucleus_file_path, radial_file_path, descriptor_file_path
    character(len=8) :: block_labels(maximum_input_symmetry_blocks)

    ! Initialize MPI and set up the I/O and scratch directories.
    call initialize_mpi_runtime_with_status (mpi_rank, mpi_process_count, processor_name, processor_name_length, &
        & start_clock_count,       &
        startup_directory, permanent_directory, scratch_directory, "RCI_MPI", banner=ci_solver_banner, &
            startup=ci_solver_mpi_startup, &
        config_app="ci-solver")
    call read_matrix_reuse_options()
    call read_davidson_options(options)
    call resolve_matrix_reuse_directory(startup_directory)
    call set_breit_abort_handler(abort_input_mpi)

    use_default_settings = cfg_flag("default_settings",.true.)
    nondefault_options_flag = merge(0,1,use_default_settings)

    ! Read the state name used to resolve the input and output paths.

    state_path_prefix = ""
    nucleus_file_path = ""
    radial_file_path = ""
    descriptor_file_path = ""
    state_name = cfg_text("conf")
    restart_file_path = rci_restart_path(state_name, mpi_rank)
    restart_template = "<scratch>/<rank>/"//trim(state_name)//".rci.rank<rank>.restart"
    matrix_generation = 0_int64
    if (save_matrix_source) then
        if (mpi_rank == 0) call system_clock(matrix_generation)
        call mpi_bcast(matrix_generation,1,mpi_integer8,0,mpi_comm_world,mpi_error_code)
    end if
    if (mpi_rank == 0) then
        nucleus_file_path = trim(permanent_directory)//"/"//nucleus_data_filename
        state_path_prefix = trim(permanent_directory)//"/"//trim(state_name)
        radial_file_path = orbital_input_path(state_path_prefix)
        descriptor_file_path = descriptor_input_path(state_path_prefix)
    end if

    do

        prerun_stage = 0

        ! Open the descriptor basis and restart matrix before setting up the requested eigenpairs.

        call initialize_machine_constants
        if (mpi_rank == 0)  call open_summary_file (state_path_prefix)
        call open_csf_blocks_mpi (descriptor_file_path, core_subshell_count, block_labels)
        if (mpi_rank == 0) call report_symmetry_blocks(block_labels)
        call connect_ci_restart_file (state_name, nucleus_file_path, radial_file_path, is_restart)
        call resolve_ci_mass(is_restart,inverse_nuclear_mass)
        call check_ci_integral_basis(abort_input_mpi)
        ! Validate the requested eigenpairs before writing mixing and restart records.
        call open_mixing_output_mpi (state_path_prefix, block_labels, options)
        if (.not. is_restart) call write_ci_restart_header()
        if (mpi_rank == 0) call report_ci_input(report,is_restart)
        call reset_ci_tables()
        call bind_matrix_run(is_restart)
        call ci_stage(1,mpi_rank)
        call start_shared(startup_directory,scratch_directory,"",mpi_rank,mpi_process_count,is_restart)
        ! A concurrent commit can occur between two ranks opening CURRENT.
        ! Use no shared objects when collective snapshots disagree.
        call ci_catalog_identity(source_id)
        root_id=source_id
        call mpi_bcast(root_id,4,mpi_integer8,0,mpi_comm_world,mpi_error_code)
        if (mpi_error_code/=mpi_success) call fail_input_io_mpi(mpi_error_code,-1,"CI catalog identity")
        agree_source=all(root_id==source_id)
        call mpi_allreduce(mpi_in_place,agree_source,1,mpi_logical,mpi_land,mpi_comm_world,mpi_error_code)
        if (mpi_error_code/=mpi_success) call fail_input_io_mpi(mpi_error_code,-1,"CI catalog agreement")
        if (.not.agree_source) then
            if (mpi_rank==0) write(output_unit,'(a)') "CI ignoring inconsistent cache snapshots"
            call discard_catalog()
        end if
        call ci_angular_identity(source_id)
        root_id=source_id
        call mpi_bcast(root_id,4,mpi_integer8,0,mpi_comm_world,mpi_error_code)
        if (mpi_error_code/=mpi_success) call fail_input_io_mpi(mpi_error_code,-1,"CI source identity")
        agree_source=all(root_id==source_id)
        call mpi_allreduce(mpi_in_place,agree_source,1,mpi_logical,mpi_land,mpi_comm_world,mpi_error_code)
        if (mpi_error_code/=mpi_success) call fail_input_io_mpi(mpi_error_code,-1,"CI source agreement")
        if (.not.agree_source) then
            if (cfg_text("angular_source")=="explicit") call fail_input_io_mpi(1,-1,"Inconsistent explicit angular set")
            if (mpi_rank==0) write(output_unit,'(a)') "CI ignoring inconsistent angular source on all ranks"
            call ci_discard_angular()
        end if
        if (mpi_rank == 0)  call write_input_summary
        call initialize_log_factorial_table

        ! Compute each rank’s part of the Slater integrals and assemble the shared table.

        call ci_stage(2,mpi_rank)
        call find_tables(table_hits)
        call mpi_allreduce(mpi_in_place,table_hits,3,mpi_logical,mpi_land,mpi_comm_world,mpi_error_code)
        if (mpi_error_code/=mpi_success) call fail_input_io_mpi(mpi_error_code,-1,"CI table coverage")
        call ci_stage(3,mpi_rank)
        call install_tables(table_hits,max_orbital_two_j)
        call ci_stage(4,mpi_rank)
        ! Table coverage is now common. Only missing groups need temporary powers.
        if (breit_power_limit > 0) call prepare_breit_powers(include_transverse_interaction, &
            table_hits(1:2),breit_power_limit,agree_radial_capacity)
        if (breit_bessel_limit > 0) call prepare_kernel_cache(include_transverse_interaction, &
            table_hits(1:2),orbital_count,breit_bessel_limit,agree_radial_capacity)
        if (.not.table_hits(0)) &
            call tabulate_slater_integrals_mpi (mpi_rank, mpi_process_count, max_orbital_two_j)

        ! Tabulate the two Breit integral groups when that interaction is enabled.
        if (include_transverse_interaction) then
            if (.not.table_hits(1)) &
            call tabulate_breit_integrals_1_mpi (mpi_rank, mpi_process_count, max_orbital_two_j)
            if (.not.table_hits(2)) &
            call tabulate_breit_integrals_2_mpi (mpi_rank, mpi_process_count, max_orbital_two_j)
        end if

        call prepare_ci_contraction()
        call ci_stage(5,mpi_rank)
        call restore_local()
        call ci_stage(10,mpi_rank)
        ! Proceed with the CI calculation
        if (mpi_rank == 0) write (output_unit, "(a)") "Solving Hamiltonian blocks"

        call solve_hamiltonian_blocks (block_labels, inverse_nuclear_mass, is_restart, options)
        if (mpi_rank == 0) call close_output(summary_output_unit, trim(state_path_prefix)//".cisum")
        call ci_stage(9,mpi_rank)
        call publish_shared()
        call mpi_barrier(mpi_comm_world,mpi_error_code)
        if (mpi_error_code/=mpi_success) call fail_input_io_mpi(mpi_error_code,-1,"CI cache preparation")
        call ci_batch_commit()
        call mpi_barrier(mpi_comm_world,mpi_error_code)
        if (mpi_error_code/=mpi_success) call fail_input_io_mpi(mpi_error_code,-1,"CI cache commit")
        call ci_stage(0,mpi_rank)
        call seal_matrix_source(restart_file_path, trim(state_path_prefix)//ci_mixing_suffix, mpi_rank, mpi_process_count, &
            & matrix_generation, source_written, settings_written)

        if (prerun_stage /= 1) exit
        prerun_stage = 2
    end do

    ! Warm restarts can append to a subset of the shards, including only a worker's file.
    call mpi_reduce(merge(1, 0, restart_written), updated_shards, 1, mpi_integer, mpi_sum, 0, mpi_comm_world, mpi_error_code)
    if (mpi_error_code /= mpi_success) call fail_input_io_mpi(mpi_error_code, -1, "Count written CI restart shards")
    if (mpi_rank == 0) then
        call report_ci_output(report, state_path_prefix, restart_template, updated_shards > 0, &
            source_written, settings_written)
        if (updated_shards > 0 .and. updated_shards < mpi_process_count) &
            write(output_unit, "(a,i0,a,i0)") "  Updated shards    ", updated_shards, " / ", mpi_process_count
    end if
    call finish_mpi_application (mpi_rank, start_clock_count)

    stop
end program rci_mpi_main
