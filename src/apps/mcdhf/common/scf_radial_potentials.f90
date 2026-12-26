module scf_radial_potentials
    use iso_fortran_env, only: real64
    use grasp_parameters, only: max_radial_points
    implicit none (type, external)
    private

    ! Exchange sources for the two spinor components of the current SCF orbital.
    real(real64), public :: large_exchange_source(max_radial_points), small_exchange_source(max_radial_points)
end module scf_radial_potentials
