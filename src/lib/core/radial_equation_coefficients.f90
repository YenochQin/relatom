module radial_equation_coefficients
    use iso_fortran_env, only: real64
    use grasp_parameters, only: max_radial_points
    implicit none (type, external)
    private

    ! Homogeneous Dirac coefficients are shared with the initial orbital estimator.
    real(real64), public :: large_equation_coefficients(max_radial_points), small_equation_coefficients(max_radial_points)
end module radial_equation_coefficients
