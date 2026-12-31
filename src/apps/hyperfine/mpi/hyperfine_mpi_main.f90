program hyperfine_mpi_main
    use hyperfine_mpi_run
    implicit none (type, external)
    type(calculation) :: job

    call start(job)
    call prepare(job)
    call load_basis(job)
    call read_options(job)
    call load_mixing(job)
    call summarize()
    call evaluate(job)
    call publish(job)
    call finish(job)
end program hyperfine_mpi_main
