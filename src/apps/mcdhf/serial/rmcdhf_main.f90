program rmcdhf_main
    use scf_job, only: job
    use scf_input, only: begin_job,open_basis,read_options,finish_job,open_summary_file,open_mixing_output
    use run_scf_iterations_interface, only: run_scf_iterations
    use machine_constants, only: initialize_machine_constants
    use radial_operations, only: initialize_physical_constants
    use angular_solver_input, only: angular_input
    implicit none (type,external)
    type(job) :: run

    call begin_job(run)
    call run%check_output()
    call initialize_machine_constants()
    call initialize_physical_constants()
    call open_summary_file(run%summary)
    call open_basis(run)
    call angular_input%preload()
    call read_options(run)
    if (run%eol) call open_mixing_output(run%mixing)
    call run%describe()
    if (run%eol) write(*,'(a)') "  Initialization"
    call run_scf_iterations(run%eol,run%orbitals,run%options,run%sort_by_error)
    call run%results()
    call finish_job(run)
end program rmcdhf_main
