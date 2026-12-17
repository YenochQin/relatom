! Independent, read-only evaluation of stored MCDHF wavefunction files.
program wavefunction_quality
    use wavefunction_quality_command, only: run_wavefunction_quality
    implicit none (type, external)
    integer :: exit_code

    exit_code = run_wavefunction_quality()
    ! Exit codes 2 and 3 are evaluation outcomes, not error termination.
    if (exit_code /= 0) stop exit_code, quiet=.true.
end program wavefunction_quality
