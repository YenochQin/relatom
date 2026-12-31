program gj_mpi
    use gj_mpi_run
    use debug_output_settings, only: trace_rank
    implicit none (type, external)
    type(calculation) :: job

    call start(job)
    trace_rank = mpi_rank
    call evaluate(job)
    call finish(job)
end program gj_mpi
