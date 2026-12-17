! Generate sparse Hamiltonian structure and angular coefficients for serial MCDHF runs.
program rangular_main
    use input_error_handling, only: close_output
    use input_error_handling, only: open_required_file
    ! Module dependencies
    use terminal_output, only: report_csf_inputs, write_line
    use, intrinsic :: iso_fortran_env, only: int64, output_unit
    use csf_descriptor_reader, only: descriptor_header_path
    use calculation_file_units, only: angular_log_unit, summary_output_unit
    use debug_output_settings, only: angular_debug_unit
    use grasp_parameters,   only:  max_orbitals
    use rangular_input, only: angular_input_options, parse_angular_options, load_angular_header, &
        load_angular_block, close_angular_input
    use lbl_angular_reuse, only: lbl_prefix_block, open_lbl_block, finish_lbl_block, save_lbl_source
    use angular_record_trace, only: close_angular_record_trace
    use rangular_profile, only: stage_clock, record_stage, close_stage_profile
    use calculation_input_defaults, only: nondefault_options_flag
    use hamiltonian_symmetry_blocks, only: csf_counts_by_block, symmetry_block_count
    use orbital_csf_basis, only: csf_count, csf_subshell_occupations, max_orbitals
    use csf_coupling_data, only: csf_angular_codes, csf_subshell_quantum_codes, csf_angular_code_count
    use calculation_state_files, only: state_files, state_name_length, files_for_state, read_state_name, read_state_settings
    use calculation_state_files, only: spin_angular_prefix
    use program_banners, only: spin_angular_banner, spin_angular_startup, angular_startup_files
    use run_timer, only: begin_run_timer, finish_run_timer, write_run_stage

    ! Procedure interfaces
    use configure_debug_output_interface, only: configure_debug_output

    ! Module dependencies
    use machine_constants, only: initialize_machine_constants

    use open_mcp_outputs_interface, only: open_mcp_outputs
    use rangular_input_summary, only: write_input_summary

    ! Module dependencies
    use log_factorial_table, only: initialize_log_factorial_table

    ! Procedure interfaces
    use open_temporary_mcp_channels_interface, only: open_temporary_mcp_channels

    ! Procedure interfaces
    use mcp_angular_coefficients, only: compute_spin_angular_coefficients
    implicit none (type, external)
    integer, parameter :: maximum_input_symmetry_blocks = 50
    integer(int64) :: start_clock_count
    integer :: core_subshell_count, symmetry_block_index
    logical ::  debug_output_enabled, is_restart, use_full_interaction
    character(len=8):: block_labels(maximum_input_symmetry_blocks)
    integer :: mpi_rank,mpi_process_count
    type(angular_input_options) :: input_options
    type(lbl_prefix_block) :: lbl_prefix
    type(state_files) :: calculation_files
    character(state_name_length+1) :: state_name
    integer(int64) :: program_start_count, stage_start_count
    character(len=16) :: input_format_name

    call parse_angular_options(input_options)
    call begin_run_timer (start_clock_count, "RANGULAR", banner=spin_angular_banner, startup=spin_angular_startup, &
        input_files=angular_startup_files(input_options%lbl_directory))
    call read_state_name(state_name)
    call read_state_settings("Full interaction? (y/n)", use_full_interaction)
    calculation_files = files_for_state(state_name)
    call write_run_stage("Input")
    if (input_options%input_filename == "") input_options%input_filename = calculation_files%descriptors
    call report_csf_inputs(output_unit, input_options%input_filename, &
        descriptor_header_path(input_options%input_filename, input_options%header_filename))
    input_format_name = "descriptors"
    program_start_count = stage_clock()
    write(output_unit,*) "Output files: ", spin_angular_prefix, ".30, ", spin_angular_prefix, ".31, ..."
    call write_line(output_unit, calculation_files%angular_log)
    write(output_unit,*)
    call open_required_file(angular_log_unit, calculation_files%angular_log, &
        action="write", status="unknown")
    write(angular_log_unit,"(A)") trim(state_name)
    mpi_rank = 0
    mpi_process_count = 1
    ! Record the choice of full or restricted CSF interactions.
    if (mpi_rank == 0) then
        if (use_full_interaction) then
            nondefault_options_flag = 0
            write(angular_log_unit,"(A)") "y            ! Full interaction"
        else
            nondefault_options_flag = 1
            write(angular_log_unit,"(A)") "n            ! Full interaction"
        end if
    end if
    ! Read the descriptor header and initialize the output channels for the angular coefficients.
    call configure_debug_output (debug_output_enabled, calculation_files%angular_debug)
    call initialize_machine_constants
    stage_start_count = stage_clock()
    call load_angular_header(input_options, core_subshell_count, maximum_input_symmetry_blocks, block_labels)
    call record_stage("input_header", 0, stage_start_count, int(csf_count,int64), storage=input_format_name)
    ! Start a new generation. LBL input can supply verified columns within each block.
    is_restart = .false.
    stage_start_count = stage_clock()
    call write_run_stage("Spin-angular coefficients")
    call open_mcp_outputs (mpi_rank, mpi_process_count, core_subshell_count, block_labels, spin_angular_prefix)
    if (nondefault_options_flag/=0 .and. mpi_rank==0) call write_input_summary
    call initialize_log_factorial_table
    call record_stage("setup_including_interaction_input", 0, stage_start_count)
    ! Generate and sort the angular contributions one symmetry block at a time.
    do symmetry_block_index = 1, symmetry_block_count
        csf_count = csf_counts_by_block(symmetry_block_index)
        if (mpi_rank == 0) then
            write (output_unit, "(/,a,i0,a,i0,/)") "Block = ", symmetry_block_index, " , csf_count = ", csf_count
        end if
        stage_start_count = stage_clock()
        allocate(csf_subshell_occupations(max_orbitals, csf_count))
        allocate(csf_subshell_quantum_codes(max_orbitals,3,csf_count))
        allocate(csf_angular_codes(csf_angular_code_count, csf_count))
        call record_stage("csf_allocation", symmetry_block_index, stage_start_count)
        stage_start_count = stage_clock()
        call load_angular_block(input_options, core_subshell_count, symmetry_block_index)
        call record_stage("csf_load", symmetry_block_index, stage_start_count, int(csf_count,int64), storage=input_format_name)
        ! Open the structure scratch channel. Coefficient channels open only when buffers spill.
        call open_temporary_mcp_channels (symmetry_block_index, 30, calculation_files%temporary)
        call open_lbl_block(input_options%lbl_directory, input_options%descriptors%basis_id, symmetry_block_index, &
            csf_count, lbl_prefix)
        call compute_spin_angular_coefficients (symmetry_block_index, is_restart, mpi_rank, mpi_process_count, &
            spin_angular_prefix, &
            & calculation_files%temporary, lbl_prefix)
        if (len(input_options%lbl_directory) > 0) call finish_lbl_block(lbl_prefix, symmetry_block_index, mpi_rank)
    end do
    if (input_options%save_lbl) call save_lbl_source(spin_angular_prefix, input_options%descriptors%basis_id, .false.)
    call close_angular_input(input_options)
    call close_angular_record_trace()
    call record_stage("program_total_including_interaction_input", 0, program_start_count)
    call close_stage_profile()
    if (summary_output_unit /= -1) close(summary_output_unit)
    call close_output(angular_log_unit, calculation_files%angular_log)
    if (debug_output_enabled .and. angular_debug_unit /= -1) close(angular_debug_unit)
    call finish_run_timer (start_clock_count)
    stop
end program rangular_main
