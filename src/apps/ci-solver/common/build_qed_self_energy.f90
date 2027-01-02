! Prepare the hydrogenic reference data and factors used in the QED self-energy estimate.
module build_qed_self_energy_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: build_qed_self_energy
contains

    ! Return orbital self-energy estimates and the CI-weighted occupations for the selected eigenstate.
    subroutine build_qed_self_energy(selected_level_position, self_energy_integrals, orbital_occupation_factors)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use grasp_parameters,   only: max_orbitals, max_radial_points
        use relativistic_parameters, only: relativity
        use atomic_calculation_state, only: nuclear_charge
        use qed_scaling, only: self_energy_integral
        use eigenstate_expansions, only: csf_mixing_coefficients
        use orbital_csf_basis, only: orbital_count, csf_count, orbital_principal_n, orbital_kappa
        use radial_wavefunctions, only: max_orbitals, current_radial_orbitals
        use csf_quantum_queries, only: csf_occupation

        ! Procedure interfaces
        use radial_density_ratio_interface, only: radial_density_ratio
        use hydrogenic_self_energy_factor_interface, only: hydrogenic_self_energy_factor
        implicit none (type, external)

        ! Arguments
        integer :: level_position
        integer, intent(in) :: selected_level_position
        real(real64), intent(out) :: self_energy_integrals(max_orbitals)
        real(real64), intent(out) :: orbital_occupation_factors(:)

        ! Local declarations
        integer :: maxiter, orbital_index, radial_index, csf_index, principal_n, kappa, last_radial_index
        real(real64) :: large_component(max_radial_points), small_component(max_radial_points)
        real(real64) :: occupation_factor, effective_nuclear_charge, ratio, scaled_self_energy
        maxiter = 20
        ! Weight each CSF occupation by the squared mixing coefficient of this eigenstate.
        do orbital_index = 1, orbital_count
            occupation_factor = 0.0_real64
            level_position = selected_level_position
            do csf_index = 1, csf_count
                occupation_factor = occupation_factor + real(csf_occupation(orbital_index, &
                    & csf_index), kind=real64)*csf_mixing_coefficients(csf_index + (level_position - 1)*csf_count)**2
            end do

            orbital_occupation_factors(orbital_index) = occupation_factor
        end do
        do orbital_index = 1, orbital_count
            principal_n = orbital_principal_n(orbital_index)
            if (principal_n <= 8) then
                ! Only orbitals with principal quantum number 8 or less can
                ! be treated by this section of code
                kappa = orbital_kappa(orbital_index)
                ! Begin by transferring the function to a temporary array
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
                self_energy_integrals(orbital_index) = self_energy_integral(scaled_self_energy, &
                    effective_nuclear_charge, relativity)

            else
                ! The self-energy for orbitals with principal quantum number
                ! greater than 8 is set to zero
                self_energy_integrals(orbital_index) = 0.0_real64
            end if
        end do
        return
    end subroutine build_qed_self_energy
end module build_qed_self_energy_interface
