module self_energy_integral_tabulation
    implicit none (type, external)

    private
    public :: tabulate_self_energy_integrals_for_cutoff
contains

    ! Estimate F(Z alpha) for each orbital included by the cutoff.
    subroutine tabulate_self_energy_integrals_for_cutoff(slfint, maximum_principal_n)
        use, intrinsic :: iso_fortran_env, only: real64
        use grasp_parameters, only: max_orbitals, max_radial_points
        use relativistic_parameters, only: relativity
        use atomic_calculation_state, only: nuclear_charge
        use qed_scaling, only: self_energy_integral
        use orbital_csf_basis, only: orbital_count, orbital_principal_n, orbital_kappa
        use radial_wavefunctions, only: current_radial_orbitals
        use radial_density_ratio_interface, only: radial_density_ratio
        use hydrogenic_self_energy_factor_interface, only: hydrogenic_self_energy_factor
        implicit none (type, external)

        ! Arguments
        real(real64), intent(out) :: slfint(max_orbitals)
        integer, intent(in) :: maximum_principal_n

        ! Local declarations
        integer :: orbital_index, principal_n, kappa, last_radial_index, radial_index
        real(real64) :: large_component(max_radial_points), small_component(max_radial_points)
        real(real64) :: effective_nuclear_charge, ratio, scaled_self_energy

        do orbital_index = 1, orbital_count
            principal_n = orbital_principal_n(orbital_index)
            if (principal_n <= maximum_principal_n) then
                kappa = orbital_kappa(orbital_index)
                last_radial_index = current_radial_orbitals%last_grid_index(orbital_index)
                large_component(1) = 0.0_real64
                small_component(1) = 0.0_real64
                do radial_index = 2, last_radial_index
                    large_component(radial_index) = current_radial_orbitals%large_components(radial_index,orbital_index)
                    small_component(radial_index) = current_radial_orbitals%small_components(radial_index,orbital_index)
                end do
                effective_nuclear_charge = nuclear_charge
                ratio = radial_density_ratio(large_component,small_component,last_radial_index,principal_n,kappa, &
                    effective_nuclear_charge)
                scaled_self_energy = ratio*hydrogenic_self_energy_factor(principal_n,kappa,effective_nuclear_charge)/ &
                    real(principal_n**3, kind=real64)
                slfint(orbital_index) = self_energy_integral(scaled_self_energy, &
                    effective_nuclear_charge, relativity)
            else
                slfint(orbital_index) = 0.0_real64
            end if
        end do
    end subroutine tabulate_self_energy_integrals_for_cutoff
end module self_energy_integral_tabulation
