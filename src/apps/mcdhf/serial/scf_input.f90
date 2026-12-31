module scf_input
    use scf_job, only: job
    use connect_mcp_files_interface, only: connect_mcp_files
    use block_level_selection, only: report_symmetry_blocks
    use load_csf_basis_data_interface, only: load_csf_basis_data
    use read_scf_options_interface, only: read_scf_options
    use open_mixing_output_interface, only: open_mixing_output
    use rmcdhf_summary_file, only: open_summary_file
    use application_config, only: load_config
    use serial_mpi_context, only: mpi_rank,mpi_process_count
    use program_banners, only: mcdhf_banner,mcdhf_startup
    use run_timer, only: begin_run_timer, finish_run_timer
    use calculation_state_files, only: serial_angular_path
    use angular_solver_input, only: angular_input
    implicit none (type,external)
    private
    public :: begin_job, open_basis, read_options, finish_job
    public :: open_mixing_output, open_summary_file
contains
    subroutine begin_job(run)
        type(job), intent(out) :: run
        call load_config("mcdhf")
        call begin_run_timer(run%started,"RMCDHF",banner=mcdhf_banner,startup=mcdhf_startup)
        mpi_rank=0
        mpi_process_count=1
        call run%configure("")
        run%angular=serial_angular_path(run%state)
    end subroutine

    subroutine open_basis(run)
        type(job), intent(inout) :: run
        integer :: closed_core,descriptor_core
        call connect_mcp_files(closed_core,size(run%labels),run%labels,run%angular)
        call load_csf_basis_data(run%descriptors,closed_core,descriptor_core,run%labels)
        if (closed_core/=descriptor_core) error stop "MCDHF closed-core subshell count mismatch"
    end subroutine

    subroutine read_options(run)
        type(job), intent(inout) :: run
        if (mpi_rank==0) call report_symmetry_blocks(run%labels)
        call read_scf_options(run%eol,run%labels,run%nucleus,run%initial,run%options)
        call run%prepare(mpi_rank==0)
    end subroutine

    subroutine finish_job(run)
        type(job), intent(inout) :: run
        call angular_input%close()
        call finish_run_timer(run%started)
    end subroutine
end module scf_input
