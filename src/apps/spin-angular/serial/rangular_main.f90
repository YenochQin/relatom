! Generate sparse Hamiltonian structure and angular coefficients for serial MCDHF runs.
program rangular_main
    use angular_lifetime, only: angular_snapshot,serial_descriptors
    use input_error_handling, only: close_output
    use input_error_handling, only: open_required_file
    ! Module dependencies
    use run_report, only: terminal_report
    use, intrinsic :: iso_fortran_env, only: int64
    use mcp_generation_options, only: angular_log_unit
    use calculation_file_units, only: summary_output_unit
    use debug_output_settings, only: angular_debug_unit
    use grasp_parameters,   only:  max_orbitals
    use rangular_input, only: angular_input_options, parse_angular_options, load_angular_header, &
        load_angular_block, close_angular_input
    use angular_output, only: angular_writer
    use angular_record_trace, only: close_angular_record_trace
    use rangular_profile, only: stage_clock, record_stage, close_stage_profile
    use calculation_input_defaults, only: nondefault_options_flag
    use hamiltonian_symmetry_blocks, only: csf_counts_by_block, symmetry_block_count
    use orbital_csf_basis, only: csf_count, csf_subshell_occupations, max_orbitals
    use csf_coupling_data, only: csf_angular_codes, csf_subshell_quantum_codes, csf_angular_code_count
    use calculation_state_files, only: state_files, state_name_length, files_for_state, read_state_name, read_state_settings
    use calculation_state_files, only: serial_angular_path
    use program_banners, only: spin_angular_banner, spin_angular_startup, angular_startup_files
    use run_timer, only: begin_run_timer, finish_run_timer

    ! Procedure interfaces
    use configure_debug_output_interface, only: configure_debug_output

    ! Module dependencies
    use machine_constants, only: initialize_machine_constants

    use open_mcp_outputs_interface, only: open_mcp_outputs
    use rangular_input_summary, only: write_input_summary, report_angular_input, report_angular_block

    ! Module dependencies
    use log_factorial_table, only: initialize_log_factorial_table

    ! Procedure interfaces
    use mcp_angular_coefficients, only: compute_spin_angular_coefficients
    implicit none (type, external)
    integer, parameter :: maximum_input_symmetry_blocks = 50
    integer(int64) :: start_clock_count
    integer :: core_subshell_count, symmetry_block_index
    logical ::  debug_output_enabled, use_full_interaction
    character(len=8):: block_labels(maximum_input_symmetry_blocks)
    type(angular_input_options) :: input_options
    type(terminal_report) :: report
    type(angular_writer) :: output
    type(state_files) :: calculation_files
    character(state_name_length+1) :: state_name
    integer(int64) :: program_start_count, stage_start_count
    character(len=16) :: input_format_name

    call parse_angular_options(input_options)
    call begin_run_timer (start_clock_count, "RANGULAR", banner=spin_angular_banner, startup=spin_angular_startup, &
        input_files=angular_startup_files(""))
    call read_state_name(state_name)
    call read_state_settings("Full interaction? (y/n)", use_full_interaction)
    calculation_files = files_for_state(state_name)
    if (input_options%input_filename == "") input_options%input_filename = calculation_files%descriptors
    input_format_name = "descriptors"
    program_start_count = stage_clock()
    call open_required_file(angular_log_unit, calculation_files%angular_log, &
        action="write", status="unknown")
    write(angular_log_unit,"(A)") trim(state_name)
    ! Record the choice of full or restricted CSF interactions.
    nondefault_options_flag = merge(0,1,use_full_interaction)
    write(angular_log_unit,"(A)") merge("y","n",use_full_interaction)//"            ! Full interaction"
    ! Read the descriptor header and initialize the output channels for the angular coefficients.
    call configure_debug_output (debug_output_enabled, calculation_files%angular_debug)
    call initialize_machine_constants
    stage_start_count = stage_clock()
    call load_angular_header(input_options, core_subshell_count, maximum_input_symmetry_blocks, block_labels)
    call record_stage("input_header", 0, stage_start_count, int(csf_count,int64), storage=input_format_name)
    stage_start_count = stage_clock()
    call open_mcp_outputs(output,serial_angular_path(state_name),core_subshell_count,input_options%descriptors%basis_id)
    call report_angular_input(report, state_name, input_options%input_filename, input_options%header_filename)
    if (nondefault_options_flag/=0) call write_input_summary
    call initialize_log_factorial_table
    call record_stage("setup_including_interaction_input", 0, stage_start_count)
    ! Generate and sort the angular contributions one symmetry block at a time.
    do symmetry_block_index = 1, symmetry_block_count
        call angular_snapshot("before_csf",0,symmetry_block_index)
        csf_count = csf_counts_by_block(symmetry_block_index)
        call report_angular_block(symmetry_block_index, block_labels(symmetry_block_index), csf_count)
        stage_start_count = stage_clock()
        call serial_descriptors%request('csf',0,symmetry_block_index, &
            (4_int64*max_orbitals+csf_angular_code_count)*csf_count)
        allocate(csf_subshell_occupations(max_orbitals, csf_count))
        allocate(csf_subshell_quantum_codes(max_orbitals,3,csf_count))
        allocate(csf_angular_codes(csf_angular_code_count, csf_count))
        call serial_descriptors%acquire(0,promised=(4_int64*max_orbitals+csf_angular_code_count)*csf_count)
        call record_stage("csf_allocation", symmetry_block_index, stage_start_count)
        stage_start_count = stage_clock()
        call load_angular_block(input_options, core_subshell_count, symmetry_block_index)
        call serial_descriptors%touch()
        call record_stage("csf_load", symmetry_block_index, stage_start_count, int(csf_count,int64), storage=input_format_name)
        call angular_snapshot("loaded_csf",0,symmetry_block_index)
        call compute_spin_angular_coefficients(symmetry_block_index,output)
    end do
    call output%prepare_completion()
    call output%finish()
    call output%publish()
    call angular_snapshot("published",0,0)
    stage_start_count=stage_clock()
    block
        use angular_reader, only: angular_dataset
        type(angular_dataset) :: published
        call published%open(output%path,0,1,symmetry_block_count)
        call output%verify_publication(published)
    end block
    call record_stage("formal_reopen_verify",0,stage_start_count,storage="formal")
    call angular_snapshot("verified",0,0)
    call close_angular_input(input_options)
    call close_angular_record_trace()
    call record_stage("program_total_including_interaction_input", 0, program_start_count)
    call close_stage_profile()
    if (summary_output_unit /= -1) close(summary_output_unit)
    call close_output(angular_log_unit, calculation_files%angular_log)
    if (debug_output_enabled .and. angular_debug_unit /= -1) close(angular_debug_unit)
    call report%output("Angular data", output%path)
    call report%output("Log", calculation_files%angular_log)
    call report%output("Summary", "fort.24", written=summary_output_unit /= -1)
    call report%output("Timings", input_options%timings_filename)
    call report%output("Presort records", input_options%records_filename)
    call report%output("Reuse statistics", input_options%reuse_statistics_path)
    call finish_run_timer (start_clock_count)
    stop
end program rangular_main
