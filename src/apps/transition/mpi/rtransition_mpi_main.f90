! Calculate radiative multipole transitions using MPI-distributed angular contributions.
! Use orbitals transformed by biorthtransform so the two orbital sets are biorthogonal.
program rtransition_mpi_main
    use application_config, only: cfg_flag, cfg_source, cfg_text
    ! Module dependencies
    use, intrinsic :: iso_fortran_env, only: int64
    use grasp_parameters, only: max_path_length
    use nucleus_data_format, only: nucleus_data_filename
    use calculation_input_defaults, only: input_mixing_file_kind, nondefault_options_flag, angular_output_dump_flag
    use machine_constants, only: initialize_machine_constants
    use radial_operations, only: initialize_physical_constants

    ! Procedure interfaces
    use calculation_state_files, only: state_name_length
    use merge_transition_csf_bases_interface, only: merge_transition_csf_bases

    use read_transition_options_interface, only: read_transition_options

    ! Module dependencies
    use log_factorial_table, only: initialize_log_factorial_table

    ! Procedure interfaces
    use transition_strengths, only: calculate_oscillator_strengths
    use radial_wavefunctions, only: initial_radial_orbitals, final_radial_orbitals

    ! Module dependencies
    use mpi_state, only: mpi_barrier, mpi_bcast, mpi_comm_world, mpi_error_code, mpi_process_count, mpi_rank, &
        processor_name, processor_name_length
    use program_banners, only: transition_banner, transition_startup
    use mpi_utilities, only: initialize_mpi_runtime_with_status
    use mpi_utilities, only: finish_mpi_application
    use mpi_nucleus_input, only: read_mpi_nucleus_data
    use mpi_shared_csf_descriptors, only: shared_csf_pool
    use run_report, only: terminal_report
    use biorthogonal_state_files, only: biorthogonal_pair, files_for_biorthogonal_pair, &
        validate_biorthogonal_input, release_biorthogonal_lock
    use transition_basis_blocks, only: transition_csf_basis_ids
    use mpi_io_errors, only: abort_input_mpi, check_mpi_status
    use transition_mpi_coordination, only: open_transition_domain, close_transition_domain, agree_stage, grant_stage, &
        confirm_multipoles, collect_angular_sort_counts, sum_transition_amplitudes
    implicit none (type, external)
    integer(int64) :: start_clock_count
    character(state_name_length+1) :: state_names(2)
    character(max_path_length) :: startup_directory, permanent_directory, scratch_directory
    character(len(startup_directory)+1+len(state_names)) :: state_path_prefixes(2)
    type(terminal_report) :: report
    type(biorthogonal_pair) :: state_pair
    type(shared_csf_pool), asynchronous :: merged_pool

    ! Initialize MPI and set up the I/O and scratch directories.
    call initialize_mpi_runtime_with_status (mpi_rank, mpi_process_count, processor_name, processor_name_length, &
        & start_clock_count,           &
        startup_directory, permanent_directory, scratch_directory, "RTRANSITION_MPI", banner=transition_banner, &
            startup=transition_startup, &
        config_app="transition")

    nondefault_options_flag = merge(0,1,cfg_flag("default_settings",.true.))
    angular_output_dump_flag = merge(1,0,cfg_flag("dump_angular_data",.true.))
    input_mixing_file_kind = merge(0,1,cfg_source())
    call initialize_machine_constants
    ! Initialize physical constants.
    call initialize_physical_constants
    ! Obtain the names of the initial and final state files
    state_names(1) = cfg_text("conf")
    state_names(2) = cfg_text("final_state")
    state_path_prefixes(1) = trim(startup_directory) // "/" // trim(state_names(1))
    state_path_prefixes(2) = trim(startup_directory) // "/" // trim(state_names(2))
    ! Load and align the initial and final CSF bases in memory.
    call merge_transition_csf_bases (state_path_prefixes, merged_pool)
    state_pair = files_for_biorthogonal_pair(state_names, input_mixing_file_kind == 0, startup_directory)
    if (mpi_rank == 0) call validate_biorthogonal_input(state_pair, state_names, transition_csf_basis_ids, abort_input_mpi)
    call mpi_barrier(mpi_comm_world, mpi_error_code)
    call check_mpi_status(mpi_error_code,"barrier mpi_comm_world")
    ! Read the nuclear parameters from nucleus.nml.
    call read_mpi_nucleus_data(trim(startup_directory)//"/"//nucleus_data_filename)

    ! Use the validated state-pair paths for both radial inputs.
    call read_transition_options(state_pair, report)
    ! Initialize the log-factorial table for angular algebra.
    call initialize_log_factorial_table
    ! Sum the rank-local amplitudes before forming strengths and let rank zero write the CSV.
    call open_transition_domain()
    call calculate_oscillator_strengths(report, state_names, state_pair%transition_files, signed_elements=.false., &
        process_layout=[mpi_process_count, mpi_rank], reduce_amplitudes=sum_transition_amplitudes, &
        report_directory=startup_directory, reduce_angular_counts=collect_angular_sort_counts, &
        confirm=confirm_multipoles, agree=agree_stage, grant=grant_stage)
    call close_transition_domain()

    deallocate(initial_radial_orbitals, final_radial_orbitals)
    call merged_pool%release()
    call finish_mpi_application (mpi_rank, start_clock_count)
    if (mpi_rank == 0) call release_biorthogonal_lock(state_pair)
end program rtransition_mpi_main
