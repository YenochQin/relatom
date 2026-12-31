program radial_density
    use radial_density_run
    use debug_output_settings, only: trace_rank
    use property_debug_output, only: configure_property_debug_output, finish_property_debug
    implicit none (type, external)
    type(calculation) :: job

    call start(job)
    trace_rank = mpi_rank
    call configure_property_debug_output("rdensity.dbg")
    call evaluate(job)
    if (mpi_rank==0) call finish_property_debug(job%report)
    call parallel_finish
end program radial_density
