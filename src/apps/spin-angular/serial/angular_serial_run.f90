! Serial run state spans the descriptor header, block loop and verified publication.
module angular_serial_run
    use iso_fortran_env, only: int64
    use application_config, only: cfg_text
    use input_error_handling, only: fail_file_io
    use angular_arguments, only: resolve_files
    use memory_settings, only: validate_memory_options
    use rangular_reuse, only: configure_angular_reuse
    use run_report, only: terminal_report
    use mcp_generation_options, only: use_first_order_restriction
    use calculation_file_units, only: summary_output_unit
    use rangular_input, only: angular_input_options, load_angular_header
    use angular_output, only: angular_writer
    use angular_reader, only: angular_dataset
    use hamiltonian_symmetry_blocks, only: csf_counts_by_block, symmetry_block_count
    use orbital_csf_basis, only: csf_count, csf_subshell_occupations, max_orbitals
    use csf_coupling_data, only: csf_angular_codes, csf_subshell_quantum_codes, csf_angular_code_count
    use calculation_state_files, only: state_files, state_name_length, files_for_state, serial_angular_path
    use program_banners, only: spin_angular_banner, spin_angular_startup, angular_startup_files
    use run_timer, only: begin_run_timer
    use machine_constants, only: initialize_machine_constants
    use open_mcp_outputs_interface, only: open_mcp_outputs
    use rangular_input_summary, only: write_input_summary, report_angular_input, report_angular_block
    use log_factorial_table, only: initialize_log_factorial_table
    implicit none (type, external)
    private
    public :: configure_serial, select_state, read_header, prepare_generation
    public :: select_block, allocate_descriptors, check_allocation, publish, verify, finish_output

    integer, parameter :: maximum_input_symmetry_blocks = 50
    type, public :: serial_run
        type(angular_input_options) :: input
        type(terminal_report) :: report
        type(angular_writer) :: output
        type(state_files) :: files
        character(state_name_length+1) :: state
        integer(int64) :: started
        integer :: core
        character(8) :: labels(maximum_input_symmetry_blocks)
    end type
contains
    subroutine configure_serial(run,cache_mib)
        type(serial_run), intent(inout) :: run
        integer, intent(in) :: cache_mib
        call resolve_files(run%input)
        call validate_memory_options()
        call configure_angular_reuse(cache_mib)
    end subroutine

    subroutine select_state(run)
        type(serial_run), intent(inout) :: run
        call begin_run_timer(run%started,"RANGULAR",banner=spin_angular_banner,startup=spin_angular_startup, &
            input_files=angular_startup_files(""))
        run%state = cfg_text("conf")
        run%files = files_for_state(run%state)
        if (run%input%input_filename=="") run%input%input_filename = run%files%descriptors
    end subroutine

    subroutine read_header(run)
        type(serial_run), intent(inout) :: run
        call initialize_machine_constants()
        call load_angular_header(run%input,run%core,size(run%labels),run%labels)
    end subroutine

    subroutine prepare_generation(run)
        type(serial_run), intent(inout) :: run
        call open_mcp_outputs(run%output,serial_angular_path(run%state),run%core,run%input%descriptors)
        call report_angular_input(run%report)
        if (use_first_order_restriction) call write_input_summary()
        call initialize_log_factorial_table()
    end subroutine

    subroutine select_block(run,index)
        type(serial_run), intent(in) :: run
        integer, intent(in) :: index
        csf_count = csf_counts_by_block(index)
        call report_angular_block(index,run%labels(index),csf_count)
    end subroutine

    subroutine allocate_descriptors(status)
        integer, intent(out) :: status
        allocate(csf_subshell_occupations(max_orbitals,csf_count), &
            csf_subshell_quantum_codes(max_orbitals,3,csf_count), &
            csf_angular_codes(csf_angular_code_count,csf_count),stat=status)
    end subroutine

    subroutine check_allocation(status,index)
        integer, intent(in) :: status,index
        if (status/=0) call fail_file_io("CSF descriptors",status,"Allocation failed",index)
    end subroutine

    subroutine publish(run)
        type(serial_run), intent(inout) :: run
        call run%output%prepare_completion()
        call run%output%finish()
        call run%output%publish()
    end subroutine

    subroutine verify(run)
        use ci_cache_io, only: ci_batch_commit
        type(serial_run), intent(in) :: run
        type(angular_dataset) :: published
        call published%open(run%output%path,0,1,symmetry_block_count)
        call run%output%verify_publication(published)
        call ci_batch_commit()
    end subroutine

    subroutine finish_output(run)
        type(serial_run), intent(inout) :: run
        if (summary_output_unit /= -1) close(summary_output_unit)
        call run%report%output("Angular data",run%output%path)
        call run%report%output("Summary","fort.24",written=summary_output_unit /= -1)
    end subroutine
end module angular_serial_run
