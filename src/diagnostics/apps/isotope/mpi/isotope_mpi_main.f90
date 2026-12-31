program isotope_mpi_main
    use isotope_mpi_run
    use debug_output_settings, only: trace_rank
    implicit none (type, external)
    type(calculation) :: job

    call start(job)
    trace_rank = mpi_rank
    call evaluate(job)
    call finish(job)
end program isotope_mpi_main
