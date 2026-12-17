! Generate indexed rank-local angular-coefficient shards for MPI MCDHF.
program rangular_mpi_main
    use input_error_handling, only: close_output
    use input_error_handling, only: open_required_file
    ! Module dependencies
    use grasp_parameters, only: max_path_length
    use terminal_output, only: report_csf_inputs
    use, intrinsic :: iso_fortran_env, only: output_unit
    use csf_descriptor_reader, only: descriptor_header_path
    use run_timer, only: write_run_stage
    use calculation_file_units, only: angular_log_unit, summary_output_unit
    use debug_output_settings, only: angular_debug_unit
    use mpi_reuse_checksum, only: verify_mpi_block_rows
    use mpi_indexed_mcp, only: indexed_mcp, finish_indexed_mcp, mpi_spin_angular_prefix
    use native_lbl_reuse, only: reuse_source, read_reuse_choice, open_reuse_source
    use mpi_indexed_mcp, only: close_indexed_mcp, mpi_spin_angular_input_prefix
    use mpi_shared_csf_descriptors, only: allocate_shared_csf
    use iso_fortran_env, only: int64
    use rangular_mpi_input, only: mpi_angular_input_options, parse_mpi_angular_options, &
        open_mpi_angular_profile, open_mpi_angular_record_trace, load_mpi_angular_header, load_mpi_angular_block, &
        close_mpi_angular_input
    use angular_record_trace, only: close_angular_record_trace
    use lbl_angular_reuse, only: lbl_prefix_block, open_lbl_block, finish_lbl_block, save_lbl_source
    use rangular_profile, only: stage_clock, record_stage, close_stage_profile
    use mpi_state, only: mpi_process_count, mpi_rank, processor_name, processor_name_length
    use calculation_input_defaults, only: nondefault_options_flag
    use hamiltonian_symmetry_blocks, only: csf_counts_by_block, symmetry_block_count
    use orbital_csf_basis, only: csf_count
    use mcp_generation_options, only: max_coulomb_multipole_rank
    use calculation_state_files, only: mpi_rank_label, state_files, state_name_length, files_for_state
    use mpi_calculation_state, only: read_mpi_state_name, read_mpi_state_settings

    ! Procedure interfaces
    use configure_debug_output_interface, only: configure_debug_output

    ! Module dependencies
    use machine_constants, only: initialize_machine_constants

    use rangular_input_summary, only: write_input_summary

    ! Module dependencies
    use log_factorial_table, only: initialize_log_factorial_table

    ! Procedure interfaces
    use open_temporary_mcp_channels_interface, only: open_temporary_mcp_channels

    ! Module dependencies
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
    type(reuse_source) :: reuse
    logical :: reuse_previous_layer
    character(max_path_length) :: startup_directory, permanent_directory, scratch_directory
    character(len=8):: block_labels(maximum_input_symmetry_blocks)
    type(mpi_angular_input_options) :: input_options
    type(lbl_prefix_block) :: lbl_prefix
    type(state_files) :: calculation_files
    type(indexed_mcp) :: indexed_output
    character(state_name_length+1) :: state_name
    integer(int64) :: program_start_count, stage_start_count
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
        input_files=angular_startup_files(input_options%lbl_directory))
    if (len(input_options%lbl_directory) > 0) then
        if (input_options%lbl_directory(1:1) /= "/") &
            input_options%lbl_directory = trim(startup_directory)//"/"//input_options%lbl_directory
    end if
    call read_mpi_state_name(state_name)
    call read_mpi_state_settings("Use zero-first partition from CSF header? (y/n)", use_zero_first_partition)
    reuse_previous_layer = .false.
    if (.not. use_zero_first_partition .and. .not. input_options%save_lbl .and. len(input_options%lbl_directory) == 0) &
        call read_reuse_choice(reuse_previous_layer,input_options%save_lbl)
    calculation_files = files_for_state(state_name)
    if (mpi_rank == 0) call write_run_stage("Input")
    if (input_options%input_filename == "") input_options%input_filename = calculation_files%descriptors
    if (mpi_rank == 0) call report_csf_inputs(output_unit, input_options%input_filename, &
        descriptor_header_path(input_options%input_filename, input_options%header_filename))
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

    if (mpi_rank == 0 .and. input_options%save_lbl) then
        if (reuse_previous_layer) then
            write(angular_log_unit,"(a)") "y"
        else
            write(angular_log_unit,"(a)") "s"
        end if
    end if

    ! Read the descriptor header and initialize the output channels for the angular coefficients.

    call configure_debug_output_mpi (debug_output_enabled, trim(permanent_directory)//"/"//calculation_files%angular_debug)
    call initialize_machine_constants
    stage_start_count = stage_clock()
    call load_mpi_angular_header(input_options,permanent_directory,core_subshell_count,maximum_input_symmetry_blocks,block_labels)
    call record_stage("input_header_and_broadcast",0,stage_start_count,storage=input_format_name)
    stage_start_count = stage_clock()

    if (mpi_rank == 0) call write_run_stage("Spin-angular coefficients")
    ! Reject an incompatible source before creating any staging shards.
    if (reuse_previous_layer) then
        call open_reuse_source(reuse,mpi_spin_angular_input_prefix(startup_directory,scratch_directory), &
            input_options%descriptors,core_subshell_count,block_labels)
    end if
    call open_mcp_outputs_mpi (core_subshell_count, block_labels, &
        mpi_spin_angular_prefix(startup_directory, scratch_directory), &
        input_options%descriptors, indexed_output)
    if (nondefault_options_flag/=0 .and. mpi_rank==0) call write_input_summary
    call initialize_log_factorial_table
    call record_stage("spin_angular_setup_including_interaction_input",0,stage_start_count)

    ! Generate and sort the angular contributions one symmetry block at a time.

    do symmetry_block_index = 1, symmetry_block_count
        csf_count = csf_counts_by_block(symmetry_block_index)
        if (mpi_rank == 0) then
            write (output_unit, "(/,a,i0,a,i0,/)") "Block = ", symmetry_block_index, " , csf_count = ", csf_count
        end if
        stage_start_count = stage_clock()
        call allocate_shared_csf(csf_count)
        call record_stage("csf_allocation",symmetry_block_index,stage_start_count,int(csf_count,int64))
        stage_start_count = stage_clock()
        call load_mpi_angular_block(input_options,core_subshell_count,symmetry_block_index)
        call record_stage("csf_load_and_broadcast",symmetry_block_index,stage_start_count,int(csf_count,int64), &
            & storage=input_format_name)
        ! Open the temporary spin-angular channels for this symmetry block.
        call open_temporary_mcp_channels (symmetry_block_index, max_coulomb_multipole_rank, &
            & calculation_files%temporary//mpi_rank_label(mpi_rank))
        call open_lbl_block(input_options%lbl_directory, indexed_output%basis_id, symmetry_block_index, csf_count, &
            lbl_prefix, verify_mpi_block_rows)
        if (allocated(reuse%blocks)) then
            reuse%block = reuse%blocks(symmetry_block_index)
            lbl_prefix%report_visits = .true.
        end if
        call compute_spin_angular_coefficients_mpi (symmetry_block_index, reuse, indexed_output, lbl_prefix)
        if (lbl_prefix%report_visits) call finish_lbl_block(lbl_prefix, symmetry_block_index, mpi_rank)
    end do
    ! Complete all staging shards collectively before promoting them to their final paths.
    if (allocated(reuse%blocks)) call close_indexed_mcp(reuse%shard)
    stage_start_count = stage_clock()
    call finish_indexed_mcp(indexed_output)
    call record_stage("directory_and_publish", 0, stage_start_count, indexed_output%group_count, storage="disk")
    if (input_options%save_lbl) call save_lbl_source(indexed_output%output_path, indexed_output%basis_id, .true.)
    call close_angular_record_trace()
    call close_mpi_angular_input(input_options)
    if (summary_output_unit /= -1) close(summary_output_unit)
    if (mpi_rank == 0) call close_output(angular_log_unit, calculation_files%angular_log)
    if (debug_output_enabled .and. angular_debug_unit /= -1) close(angular_debug_unit)
    call record_stage("program_before_finalize_including_interaction_input",0,program_start_count)
    call close_stage_profile()
    call finish_mpi_application (mpi_rank, start_clock_count)
    stop
end program rangular_mpi_main
