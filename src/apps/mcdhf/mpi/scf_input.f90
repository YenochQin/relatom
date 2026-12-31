module scf_input
    use scf_job, only: job
    use connect_mcp_files_interface, only: connect_mcp_files
    use block_level_selection, only: report_symmetry_blocks
    use load_csf_basis_data_mpi_interface, only: load_csf_basis_data_mpi
    use read_scf_options_mpi_interface, only: read_scf_options_mpi
    use open_mixing_output_interface, only: open_mixing_output
    use rmcdhf_summary_file, only: open_summary_file
    use mpi_state, only: mpi_process_count,mpi_rank,processor_name,processor_name_length
    use mpi_utilities, only: initialize_mpi_runtime_with_status,finish_mpi_application
    use mpi_mcp_calculation_input, only: angular_shard_path
    use program_banners, only: mcdhf_banner,mcdhf_mpi_startup
    use grasp_parameters, only: max_path_length
    use rmcdhf_mcp_io, only: close_mcp_input
    implicit none (type,external)
    private
    public :: begin_job, open_basis, read_options, finish_job
    public :: open_mixing_output, open_summary_file
contains
    subroutine begin_job(run)
        type(job), intent(out) :: run
        character(max_path_length) :: startup,permanent,scratch
        call initialize_mpi_runtime_with_status(mpi_rank,mpi_process_count,processor_name,processor_name_length, &
            run%started,startup,permanent,scratch,"RMCDHF_MPI",banner=mcdhf_banner,startup=mcdhf_mpi_startup, &
            config_app="mcdhf")
        call run%configure(trim(permanent)//"/")
        run%angular=angular_shard_path(startup,scratch)
    end subroutine

    subroutine open_basis(run)
        type(job), intent(inout) :: run
        integer :: closed_core,descriptor_core
        call connect_mcp_files(closed_core,size(run%labels),run%labels,run%angular)
        call load_csf_basis_data_mpi(run%descriptors,closed_core,descriptor_core,run%labels)
        if (closed_core/=descriptor_core) error stop "MCDHF closed-core subshell count mismatch"
    end subroutine

    subroutine read_options(run)
        type(job), intent(inout) :: run
        if (mpi_rank==0) call report_symmetry_blocks(run%labels)
        call read_scf_options_mpi(run%eol,run%labels,run%nucleus,run%initial,run%options)
        call run%prepare(mpi_rank==0)
    end subroutine

    subroutine finish_job(run)
        type(job), intent(inout) :: run
        call close_mcp_input()
        call finish_mpi_application(mpi_rank,run%started)
    end subroutine
end module scf_input
