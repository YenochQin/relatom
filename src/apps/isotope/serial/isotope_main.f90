program isotope_main
    use isotope_run
    implicit none (type, external)
    type(calculation) :: job

    call start(job)
    call evaluate(job)
    call finish(job)
end program isotope_main
