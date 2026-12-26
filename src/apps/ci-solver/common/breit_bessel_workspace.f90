module breit_bessel_workspace
    use, intrinsic :: iso_fortran_env, only: real64
    use grasp_parameters, only: max_radial_points
    implicit none (type, external)
    private :: real64, max_radial_points

    ! Wave numbers in inverse Bohr for each orbital pair.
    real(real64) :: breit_photon_wave_numbers(2)
    ! Normalized kernels Phi_K(kr)-1 and Psi_K(kr)-1 by rank slot, pair and grid point.
    real(real64) :: breit_phi_minus_one(2, 2, max_radial_points), breit_psi_minus_one(2, 2, max_radial_points)
end module breit_bessel_workspace
