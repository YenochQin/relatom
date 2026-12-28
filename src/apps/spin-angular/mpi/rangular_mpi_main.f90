! Generate ANG-CSFS rank-local angular-coefficient shards for MPI MCDHF.
program rangular_mpi_main
    use angular_lifetime, only: angular_snapshot
    use input_error_handling, only: close_output
    use input_error_handling, only: open_required_file
    ! Module dependencies
    use grasp_parameters, only: max_path_length
    use run_report, only: terminal_report, report_for_rank
    use mcp_generation_options, only: angular_log_unit
    use calculation_file_units, only: summary_output_unit
    use debug_output_settings, only: angular_debug_unit
    use angular_output, only: angular_writer, angular_parent
    use mpi_mcp_calculation_input, only: angular_shard_path, open_angular_shards
    use angular_parent_input, only: open_parent, read_reuse_choice
    use angular_sort_budget, only: read_sort_policy, sort_policy
    use mpi_memory_budget, only: open_memory_domain, close_memory_domain
    use mpi_f08, only: mpi_comm, mpi_barrier, mpi_comm_world, mpi_success
    use mpi_io_errors, only: fail_input_io_mpi
    use mpi_shared_csf_descriptors, only: allocate_shared_csf,resident_csf_bytes
    use iso_fortran_env, only: int64
    use rangular_mpi_input, only: csv_template, mpi_angular_input_options, parse_mpi_angular_options, &
        open_mpi_angular_profile, open_mpi_angular_record_trace, load_mpi_angular_header, load_mpi_angular_block, &
        close_mpi_angular_input
    use angular_record_trace, only: close_angular_record_trace
    use rangular_profile, only: stage_clock, record_stage, close_stage_profile
    use mpi_state, only: mpi_process_count, mpi_rank, processor_name, processor_name_length
    use calculation_input_defaults, only: nondefault_options_flag
    use hamiltonian_symmetry_blocks, only: csf_counts_by_block, symmetry_block_count
    use orbital_csf_basis, only: csf_count
    use calculation_state_files, only: state_files, state_name_length, files_for_state
    use mpi_calculation_state, only: read_mpi_state_name, read_mpi_state_settings

    ! Procedure interfaces
    use configure_debug_output_interface, only: configure_debug_output

    ! Module dependencies
    use machine_constants, only: initialize_machine_constants

    use rangular_input_summary, only: write_input_summary, report_angular_input, report_angular_block

    ! Module dependencies
    use log_factorial_table, only: initialize_log_factorial_table

    use program_banners, only: spin_angular_banner, spin_angular_startup, angular_startup_files
    use mpi_utilities, only: initialize_mpi_runtime_with_status
    use mpi_utilities, only: finish_mpi_application

    ! Procedure interfaces
    use configure_debug_output_mpi_interface, only: configure_debug_output_mpi
    use open_mcp_outputs_mpi_interface, only: open_mcp_outputs_mpi
    use mcp_angular_coefficients_mpi, only: compute_spin_angular_coefficients_mpi
    implicit none (type, external)
    integer, parameter :: maximum_input_symmetry_blocks = 50
    integer :: core_subshell_count, symmetry_block_index
    integer(int64) :: start_clock_count
    logical ::  debug_output_enabled, use_zero_first_partition
    type(angular_parent) :: reuse
    logical :: reuse_previous_layer
    character(max_path_length) :: startup_directory, permanent_directory, scratch_directory
    character(len=8):: block_labels(maximum_input_symmetry_blocks)
    type(mpi_angular_input_options) :: input_options
    type(sort_policy) :: policy
    type(mpi_comm) :: memory_domain
    integer :: barrier_status, report_mode
    character(:), allocatable :: path
    type(state_files) :: calculation_files
    type(terminal_report) :: report
    type(angular_writer) :: output
    character(state_name_length+1) :: state_name
    integer(int64) :: program_start_count, stage_start_count, completion_start
    character(len=16) :: input_format_name
    call parse_mpi_angular_options(input_options)
    startup_directory = " "
    permanent_directory = " "
    scratch_directory = " "
    ! Initialize MPI and set up the I/O and scratch directories.
    call initialize_mpi_runtime_with_status (mpi_rank, mpi_process_count, processor_name, processor_name_length, &
        & start_clock_count, &
        startup_directory, permanent_directory, scratch_directory, "RANGULAR_MPI", banner=spin_angular_banner, &
            startup=spin_angular_startup, &
        input_files=angular_startup_files(""))
    report = report_for_rank(mpi_rank, mpi_process_count)
    policy = read_sort_policy()
    call open_memory_domain(memory_domain,report_mode,policy%mode,policy%cap)
    call read_mpi_state_name(state_name)
    call read_mpi_state_settings("Use zero-first partition from CSF header? (y/n)", use_zero_first_partition)
    reuse_previous_layer = .false.
    if (.not. use_zero_first_partition) call read_reuse_choice(reuse_previous_layer)
    calculation_files = files_for_state(state_name)
    if (input_options%input_filename == "") input_options%input_filename = calculation_files%descriptors
    if (mpi_rank == 0) then
        call open_required_file(angular_log_unit, trim(startup_directory)//"/"//calculation_files%angular_log, &
            action="write", status="unknown")
        write(angular_log_unit,"(A)") trim(state_name)
    end if
    call open_mpi_angular_profile(input_options)
    call open_mpi_angular_record_trace(input_options)
    input_format_name = "descriptors"
    program_start_count = stage_clock()
    ! Log whether to take the zero-first partition from the descriptor header.
    nondefault_options_flag = merge(1, 0, use_zero_first_partition)
    if (mpi_rank == 0) write(angular_log_unit,"(A)") &
        merge("y", "n", use_zero_first_partition)//"            ! Use zero-first partition from descriptor header"

    if (mpi_rank == 0 .and. .not. use_zero_first_partition) &
        write(angular_log_unit,"(a)") merge("y","n",reuse_previous_layer)

    ! Read the descriptor header and initialize the output channels for the angular coefficients.

    call configure_debug_output_mpi (debug_output_enabled, trim(permanent_directory)//"/"//calculation_files%angular_debug)
    call initialize_machine_constants
    stage_start_count = stage_clock()
    call load_mpi_angular_header(input_options,permanent_directory,core_subshell_count,maximum_input_symmetry_blocks,block_labels)
    call record_stage("input_header_and_broadcast",0,stage_start_count,storage=input_format_name)
    stage_start_count = stage_clock()

    path = angular_shard_path(startup_directory,scratch_directory)
    if (reuse_previous_layer) call open_parent(reuse,path,input_options%descriptors,core_subshell_count,block_labels)
    call open_mcp_outputs_mpi(core_subshell_count,path,input_options%descriptors,output)
    if (mpi_rank == 0) call report_angular_input(report, state_name, input_options%input_filename, &
        input_options%header_filename, reuse_previous_layer)
    if (nondefault_options_flag/=0 .and. mpi_rank==0) call write_input_summary
    call initialize_log_factorial_table
    call record_stage("spin_angular_setup_including_interaction_input",0,stage_start_count)

    ! Generate and sort the angular contributions one symmetry block at a time.

    do symmetry_block_index = 1, symmetry_block_count
        call angular_snapshot("before_csf",mpi_rank,symmetry_block_index)
        csf_count = csf_counts_by_block(symmetry_block_index)
        if (mpi_rank == 0) then
            ! Plan 0024 [block-entry] The banner precedes communicator setup and shared-window allocation.
            ! Check csf_allocation and csf_load_and_broadcast in each rank's CSV for completed steps.
            call report_angular_block(symmetry_block_index, block_labels(symmetry_block_index), csf_count)
        end if
        stage_start_count = stage_clock()
        call allocate_shared_csf(csf_count,block=symmetry_block_index)
        call record_stage("csf_allocation",symmetry_block_index,stage_start_count,int(csf_count,int64))
        stage_start_count = stage_clock()
        call load_mpi_angular_block(input_options,core_subshell_count,symmetry_block_index)
        call record_stage("csf_load_and_broadcast",symmetry_block_index,stage_start_count,int(csf_count,int64), &
            & storage=input_format_name)
        if (allocated(reuse%blocks)) reuse%block = reuse%blocks(symmetry_block_index)
        ! Plan 0024 [block-entry] This detail snapshot lies between the load and coefficient-buffer timers.
        call angular_snapshot("loaded_csf",mpi_rank,symmetry_block_index,resident_csf_bytes())
        call compute_spin_angular_coefficients_mpi(symmetry_block_index,output,reuse,memory_domain,report_mode,policy)
    end do
    call close_memory_domain(memory_domain)
    if (allocated(reuse%blocks)) call reuse%dataset%close()
    stage_start_count = stage_clock()
    call output%prepare_completion()
    completion_start=stage_clock()
    call mpi_barrier(mpi_comm_world,barrier_status)
    if (barrier_status /= mpi_success) call fail_input_io_mpi(barrier_status,-1,"Prepare angular shards")
    call record_stage("formal_prepare_wait",0,completion_start,storage="mpi")
    call output%finish()
    completion_start=stage_clock()
    call mpi_barrier(mpi_comm_world,barrier_status)
    if (barrier_status /= mpi_success) call fail_input_io_mpi(barrier_status,-1,"Complete angular shards")
    call record_stage("formal_seal_wait",0,completion_start,storage="mpi")
    call output%publish()
    call angular_snapshot("published",mpi_rank,0)
    completion_start=stage_clock()
    call mpi_barrier(mpi_comm_world,barrier_status)
    if (barrier_status /= mpi_success) call fail_input_io_mpi(barrier_status,-1,"Publish angular shards")
    call record_stage("formal_publish_wait",0,completion_start,storage="mpi")
    completion_start=stage_clock()
    block
        use angular_reader, only: angular_dataset
        type(angular_dataset) :: published
        call open_angular_shards(published,output%path,symmetry_block_count)
        call output%verify_publication(published)
    end block
    call record_stage("formal_reopen_verify",0,completion_start,storage="formal")
    call angular_snapshot("verified",mpi_rank,0)
    completion_start=stage_clock()
    call mpi_barrier(mpi_comm_world,barrier_status)
    if (barrier_status /= mpi_success) call fail_input_io_mpi(barrier_status,-1,"Verify published angular shards")
    call record_stage("formal_verify_wait",0,completion_start,storage="mpi")
    call record_stage("directory_and_publish",0,stage_start_count,output%group_count,storage="ANG-CSFS")
    call close_angular_record_trace()
    call close_mpi_angular_input(input_options)
    if (summary_output_unit /= -1) close(summary_output_unit)
    if (mpi_rank == 0) call close_output(angular_log_unit, calculation_files%angular_log)
    if (debug_output_enabled .and. angular_debug_unit /= -1) close(angular_debug_unit)
    call record_stage("program_before_finalize_including_interaction_input",0,program_start_count)
    call close_stage_profile()
    call report%output("Angular data", "<scratch>/mpi_<rank>.spin-angular")
    call report%output("Log", trim(startup_directory)//"/"//calculation_files%angular_log)
    call report%output("Summary", "<scratch>/000/fort.24", written=summary_output_unit /= -1)
    call report%output("Timings", csv_template(input_options%timings_filename))
    call report%output("Presort records", csv_template(input_options%records_filename))
    call finish_mpi_application (mpi_rank, start_clock_count)
    stop
end program rangular_mpi_main
