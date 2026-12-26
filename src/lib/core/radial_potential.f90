module radial_potential
    use iso_fortran_env, only: real64
    use grasp_parameters, only: max_radial_points
    implicit none (type, external)
    private

    ! Divide the orbital Y potential by radius in the radial Dirac equations.
    real(real64), public :: orbital_y_potential(max_radial_points)
end module radial_potential
