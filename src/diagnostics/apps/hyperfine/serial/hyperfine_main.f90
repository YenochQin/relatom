program hyperfine_main
    use hyperfine_run
    use property_debug_output, only: configure_property_debug_output, finish_property_debug
    implicit none (type, external)
    type(calculation) :: job

    call start(job)
    call configure_property_debug_output("hyperfine.dbg")
    call evaluate(job)
    call finish_property_debug(job%report)
    call finish(job)
end program hyperfine_main
