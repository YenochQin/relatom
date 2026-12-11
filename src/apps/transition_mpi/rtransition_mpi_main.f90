! Calculate radiative multipole transitions using MPI-distributed angular contributions.
! Use orbitals transformed by biorthtransform so the two orbital sets are biorthogonal.
program rtransition_mpi_main
    ! Module dependencies
    use, intrinsic :: iso_fortran_env, only: int64, output_unit
    use run_timer, only: write_run_stage
    use nucleus_data_format, only: nucleus_data_filename
    use calculation_input_defaults, only: input_mixing_file_kind, nondefault_options_flag, angular_output_dump_flag
    use yes_no_input, only: read_yes_no
    use mpi_io_errors, only: terminal_abort => abort_input_mpi
    use machine_constants, only: initialize_machine_constants
    use physical_constants, only: initialize_physical_constants

    ! Procedure interfaces
    use calculation_state_files, only: state_name_length
    use mpi_calculation_state, only: read_mpi_state_pair
    use merge_transition_csf_bases_interface, only: merge_transition_csf_bases

    use read_transition_options_interface, only: read_transition_options

    ! Module dependencies
    use log_factorial_table, only: initialize_log_factorial_table

    ! Procedure interfaces
    use transition_strengths, only: calculate_oscillator_strengths
    use radial_wavefunctions, only: initial_radial_orbitals, final_radial_orbitals

    ! Module dependencies
    use mpi_state, only: mpi_barrier, mpi_bcast, mpi_comm_world, mpi_error_code, mpi_integer, mpi_process_count, mpi_rank, &
        processor_name, processor_name_length

    use program_banners, only: transition_banner, transition_startup
    use mpi_utilities, only: initialize_mpi_runtime_with_status
    use mpi_utilities, only: finish_mpi_application
    use mpi_nucleus_input, only: read_mpi_nucleus_data
    use mpi_shared_csf_descriptors, only: shared_csf_pool
    use biorthogonal_state_files, only: report_pair_inputs, biorthogonal_pair, files_for_biorthogonal_pair, &
        validate_biorthogonal_input, release_biorthogonal_lock
    use transition_basis_blocks, only: transition_csf_basis_ids
    use mpi_io_errors, only: abort_input_mpi
    implicit none (type, external)
    integer :: ntest
    integer(int64) :: start_clock_count
    logical :: use_default_settings
    logical :: dump_angular_data
    logical :: read_ci_mixing
    character(state_name_length+1) :: state_names(2)
    character(len=128) :: startup_directory, permanent_directory, scratch_directory
    character(len(startup_directory)+1+len(state_names)) :: state_path_prefixes(2)
    type(biorthogonal_pair) :: state_pair
    type(shared_csf_pool), asynchronous :: merged_pool

    ! Initialize MPI and set up the I/O and scratch directories.
    call initialize_mpi_runtime_with_status (mpi_rank, mpi_process_count, processor_name, processor_name_length, &
        & start_clock_count,           &
        startup_directory, permanent_directory, scratch_directory, "RTRANSITION_MPI", banner=transition_banner, &
            startup=transition_startup)


    ntest = 1001

    if (mpi_rank == 0) then
        use_default_settings = read_yes_no("Default settings? (y/n)", abort_handler=terminal_abort)
        if (use_default_settings) then
            nondefault_options_flag = 0
            angular_output_dump_flag = 1
        else
            nondefault_options_flag = 1
            dump_angular_data = read_yes_no("Dump angular data to file? (y/n)", abort_handler=terminal_abort)
            if (dump_angular_data) then
                angular_output_dump_flag = 1
            else
                angular_output_dump_flag = 0
            end if
        end if
        read_ci_mixing = read_yes_no("Read mixing coefficients from a configuration interaction calculation? (y/n)", &
            abort_handler=terminal_abort)
        if (read_ci_mixing) then
            input_mixing_file_kind = 0
        else
            input_mixing_file_kind = 1
        end if
    end if
    call mpi_bcast (nondefault_options_flag,1,mpi_integer,0,mpi_comm_world,mpi_error_code)
    call mpi_bcast (angular_output_dump_flag,1,mpi_integer,0,mpi_comm_world,mpi_error_code)
    call mpi_bcast (input_mixing_file_kind,1,mpi_integer,0,mpi_comm_world,mpi_error_code)
    ! Initialize machine-dependent constants.
    call initialize_machine_constants
    ! Initialize physical constants.
    call initialize_physical_constants
    ! Obtain the names of the initial and final state files
    call read_mpi_state_pair(state_names)
    state_path_prefixes(1) = trim(startup_directory) // "/" // trim(state_names(1))
    state_path_prefixes(2) = trim(startup_directory) // "/" // trim(state_names(2))
    ! Load and align the initial and final CSF bases in memory.
    if (mpi_rank == 0) then
        write (output_unit, *) "Initial state path (state_path_prefixes(1)) = ",trim(state_path_prefixes(1))
        write (output_unit, *) "Final state path (state_path_prefixes(2)) = ",trim(state_path_prefixes(2))
    end if

    call merge_transition_csf_bases (state_path_prefixes, merged_pool)
    state_pair = files_for_biorthogonal_pair(state_names, input_mixing_file_kind == 0, startup_directory)
    if (mpi_rank == 0) call report_pair_inputs(state_pair, state_names, include_transformed=.true.)
    if (mpi_rank == 0) call validate_biorthogonal_input(state_pair, state_names, transition_csf_basis_ids, abort_input_mpi)
    call mpi_barrier(mpi_comm_world, mpi_error_code)
    ! Read the nuclear parameters from nucleus.nml.
    call read_mpi_nucleus_data(trim(startup_directory)//"/"//nucleus_data_filename)

    ! Use the validated state-pair paths for both radial inputs.
    call read_transition_options (state_pair%transition_files)
    ! Initialize the log-factorial table for angular algebra.
    call initialize_log_factorial_table
    ! Sum the rank-local amplitudes before forming strengths and let rank zero write the CSV.
    if (mpi_rank == 0) call write_run_stage("Transition")
    call calculate_oscillator_strengths(state_names, state_pair%transition_files, signed_elements=.false., &
        process_layout=[mpi_process_count, mpi_rank], reduce_amplitudes=sum_transition_amplitudes, &
        report_directory=startup_directory, reduce_angular_counts=collect_angular_sort_counts)

    deallocate(initial_radial_orbitals, final_radial_orbitals)
    call merged_pool%release()
    call finish_mpi_application (mpi_rank, start_clock_count, "RTRANSITION_MPI")
    if (mpi_rank == 0) call release_biorthogonal_lock(state_pair)

contains
    subroutine collect_angular_sort_counts(counts)
        use mpi_f08, only: mpi_comm_world, mpi_integer8, mpi_reduce, mpi_success, mpi_sum
        use mpi_io_errors, only: fail_input_io_mpi

        integer(int64), intent(inout) :: counts(2)
        integer(int64) :: global_counts(2)
        integer :: reduction_status

        call mpi_reduce(counts, global_counts, size(counts), mpi_integer8, mpi_sum, 0, mpi_comm_world, reduction_status)
        if (reduction_status /= mpi_success) call fail_input_io_mpi(reduction_status, 0, &
            "transition angular sort summary reduction")
        if (mpi_rank == 0) counts = global_counts
    end subroutine collect_angular_sort_counts

    subroutine sum_transition_amplitudes(primary_amplitude, babushkin_amplitude)
        use, intrinsic :: iso_fortran_env, only: real64
        use mpi_state, only: mpi_allreduce, mpi_comm_world, mpi_double_precision, mpi_error_code, mpi_sum
        real(real64), intent(inout) :: primary_amplitude, babushkin_amplitude
        real(real64) :: local_primary_amplitude, local_babushkin_amplitude
        local_primary_amplitude = primary_amplitude
        local_babushkin_amplitude = babushkin_amplitude
        call mpi_allreduce(local_primary_amplitude, primary_amplitude, 1, mpi_double_precision, mpi_sum, mpi_comm_world, &
            & mpi_error_code)
        call mpi_allreduce(local_babushkin_amplitude, babushkin_amplitude, 1, mpi_double_precision, mpi_sum, mpi_comm_world, &
            & mpi_error_code)
    end subroutine sum_transition_amplitudes
end program rtransition_mpi_main
