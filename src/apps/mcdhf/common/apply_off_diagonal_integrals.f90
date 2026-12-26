! Add off-diagonal one-electron contributions to the orbital exchange sources.
module apply_off_diagonal_integrals_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: apply_off_diagonal_integrals
contains

    ! Use each partner orbital's derivative, kappa and nuclear potential with its off-diagonal coefficient.
    subroutine apply_off_diagonal_integrals
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use atomic_calculation_state, only: speed_of_light_au
        use radial_grid_state, only: radial_grid, radial_derivative_over_radius, transformed_grid_step
        use nuclear_potential_state, only: negative_radius_times_potential
        use orbital_csf_basis, only: orbital_kappa
        use scf_radial_potentials, only: large_exchange_source, small_exchange_source
        use scf_iteration_state, only: direct_coefficient_count, direct_coefficients, direct_orbital_indices
        use radial_quadrature_workspace, only: radial_workspace_a, radial_workspace_b
        use radial_wavefunctions, only: current_radial_orbitals
        use radial_wavefunction_derivatives, only: differentiate_radial_wavefunctions
        implicit none (type, external)

        ! Local declarations
        integer :: direct_coefficient_index, orbital_index, partner_last_grid_index, radial_index
        real(real64) :: twice_speed_of_light, direct_coefficient, orbital_kappa_real, inverse_grid_derivative_step, &
            partner_large_component, partner_small_component, scaled_negative_radius_times_potential

        twice_speed_of_light = speed_of_light_au + speed_of_light_au
        do direct_coefficient_index = 1, direct_coefficient_count
            orbital_index = direct_orbital_indices(direct_coefficient_index)
            call differentiate_radial_wavefunctions (orbital_index)
            partner_last_grid_index = current_radial_orbitals%last_grid_index(orbital_index)
            direct_coefficient = direct_coefficients(direct_coefficient_index)
            orbital_kappa_real = real(orbital_kappa(orbital_index), kind=real64)
            do radial_index = 2, partner_last_grid_index
                inverse_grid_derivative_step = 1.0_real64/(transformed_grid_step*radial_derivative_over_radius(radial_index))
                partner_large_component = current_radial_orbitals%large_components(radial_index,orbital_index)
                partner_small_component = current_radial_orbitals%small_components(radial_index,orbital_index)
                scaled_negative_radius_times_potential = negative_radius_times_potential(radial_index)/speed_of_light_au
                large_exchange_source(radial_index) = large_exchange_source(radial_index) + direct_coefficient* &
                    (radial_workspace_a(radial_index)*inverse_grid_derivative_step+ &
                    orbital_kappa_real*partner_large_component-(twice_speed_of_light*radial_grid(radial_index)+ &
                        scaled_negative_radius_times_potential)*partner_small_component)
                small_exchange_source(radial_index) = small_exchange_source(radial_index) + direct_coefficient* &
                    (radial_workspace_b(radial_index)*inverse_grid_derivative_step-orbital_kappa_real*partner_small_component+ &
                    scaled_negative_radius_times_potential*partner_large_component)
            end do
        end do
        return
    end subroutine apply_off_diagonal_integrals
end module apply_off_diagonal_integrals_interface
