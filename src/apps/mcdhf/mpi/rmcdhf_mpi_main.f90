program rmcdhf_mpi_main
    use config_file, only: report_angular_identity
    use scf_job, only: job
    use scf_input, only: begin_job,open_basis,read_options,finish_job,open_summary_file,open_mixing_output
    use run_scf_iterations_mpi_interface, only: run_scf_iterations_mpi
    use machine_constants, only: initialize_machine_constants
    use radial_operations, only: initialize_physical_constants
    use mpi_state, only: mpi_rank
    use rmcdhf_mcp_io, only: read_mcp_options
    implicit none (type,external)
    type(job) :: run

    if (report_angular_identity()) stop
    call begin_job(run)
    call read_mcp_options()
    if (mpi_rank==0) call run%check_output()
    call initialize_machine_constants()
    call initialize_physical_constants()
    if (mpi_rank==0) call open_summary_file(run%summary)
    call open_basis(run)
    call read_options(run)
    if (mpi_rank==0.and.run%eol) call open_mixing_output(run%mixing)
    if (mpi_rank==0) then
        call run%describe()
        if (run%eol) write(*,'(a)') "  Initialization"
    end if
    call run_scf_iterations_mpi(run%eol,run%orbitals,run%options,run%sort_by_error)
    if (mpi_rank==0) call run%results()
    call finish_job(run)
end program rmcdhf_mpi_main
