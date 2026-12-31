program radial_density
    use radial_density_run
    implicit none (type, external)
    type(calculation) :: job

    call start(job)
    call evaluate(job)
    call parallel_finish
end program radial_density
