! Add off-diagonal one-electron contributions to the orbital exchange sources.
module apply_off_diagonal_integrals_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: apply_off_diagonal_integrals
contains

    ! Use each partner orbital's derivative, kappa and nuclear potential with its off-diagonal coefficient.
    subroutine apply_off_diagonal_integrals
        use radial_grid_factors, only: consume_factor_columns
        use scf_radial_factors, only: scf_factor_count
        use scf_iteration_state, only: direct_coefficient_count

        if (direct_coefficient_count == 0) return
        call consume_factor_columns(scf_factor_count(),accumulate_sources)
    end subroutine apply_off_diagonal_integrals

    subroutine accumulate_sources(columns)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use relativistic_parameters, only: relativity
        use radial_grid_state, only: radial_grid, radial_derivative_over_radius, transformed_grid_step
        use nuclear_potential_state, only: negative_radius_times_potential
        use orbital_csf_basis, only: orbital_kappa
        use scf_radial_potentials, only: large_exchange_source, small_exchange_source
        use scf_iteration_state, only: direct_coefficient_count, direct_coefficients, direct_orbital_indices
        use radial_quadrature_workspace, only: radial_workspace_a, radial_workspace_b
        use radial_wavefunctions, only: current_radial_orbitals
        use radial_wavefunction_derivatives, only: differentiate_radial_wavefunctions
        implicit none (type, external)

        real(real64), contiguous, optional, intent(in) :: columns(2:,:)

        ! Local declarations
        integer :: cached
        integer :: direct_coefficient_index, orbital_index, partner_last_grid_index, radial_index
        real(real64) :: twice_speed_of_light, direct_coefficient, orbital_kappa_real, inverse_grid_derivative_step, &
            partner_large_component, partner_small_component, scaled_negative_radius_times_potential

        cached = 0
        if (present(columns)) cached = size(columns,2)
        twice_speed_of_light = relativity%twice_speed_of_light()
        do direct_coefficient_index = 1, direct_coefficient_count
            orbital_index = direct_orbital_indices(direct_coefficient_index)
            call differentiate_radial_wavefunctions (orbital_index)
            partner_last_grid_index = current_radial_orbitals%last_grid_index(orbital_index)
            direct_coefficient = direct_coefficients(direct_coefficient_index)
            orbital_kappa_real = real(orbital_kappa(orbital_index), kind=real64)
            do radial_index = 2, partner_last_grid_index
                if (cached >= 1) then
                    inverse_grid_derivative_step = columns(radial_index,1)
                else
                    inverse_grid_derivative_step = 1.0_real64/(transformed_grid_step*radial_derivative_over_radius(radial_index))
                end if
                partner_large_component = current_radial_orbitals%large_components(radial_index,orbital_index)
                partner_small_component = current_radial_orbitals%small_components(radial_index,orbital_index)
                if (cached == 2) then
                    scaled_negative_radius_times_potential = columns(radial_index,2)
                else
                    scaled_negative_radius_times_potential = negative_radius_times_potential(radial_index)/ &
                        relativity%speed_of_light_au
                end if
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
    end subroutine accumulate_sources
end module apply_off_diagonal_integrals_interface
