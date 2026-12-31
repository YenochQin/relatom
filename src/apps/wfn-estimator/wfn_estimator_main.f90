program wfn_estimator_main
    use wfn_estimator_run
    implicit none (type, external)
    type(calculation) :: job

    call start(job)
    call estimate(job)
    call orthogonalize_and_write(job)
    call finish(job)
end program wfn_estimator_main
