program gj
    use gj_run
    implicit none (type, external)
    type(calculation) :: job

    call start(job)
    call evaluate(job)
    call finish(job)
end program gj
