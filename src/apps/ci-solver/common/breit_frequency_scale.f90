module breit_frequency_scale
    ! Module dependencies
    use, intrinsic :: iso_fortran_env, only: real64
    implicit none (type, external)

    ! Module interface
    private :: real64

    ! Dimensionless multiplier of the orbital-energy difference divided by c in the transverse Breit kernel.
    real(real64) :: transverse_photon_frequency_scale
end module breit_frequency_scale
