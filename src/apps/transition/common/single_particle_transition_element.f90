module single_particle_transition_element_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: single_particle_transition_element
contains

    ! Reduced one-electron multipole elements in the Brink and Satchler convention.
    ! The first and second merged indices refer to the initial and final radial orbital sets, respectively.
    subroutine single_particle_transition_element(first_orbital, second_orbital, coulomb_element, babushkin_element, &
        & magnetic_element)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use transition_bessel_workspace, only: transition_spherical_bessel_values, cross_component_product_difference, &
            same_component_product_sum
        use map_merged_orbitals_interface, only: merged_to_final_orbital_index, merged_to_initial_orbital_index
        use atomic_calculation_state, only: speed_of_light_au, vacuum_speed_of_light_au
        use radial_grid_state, only: radial_point_count, radial_grid_derivative
        use orbital_csf_basis, only: orbital_kappa, orbital_two_j
        use transition_matrix_workspace, only: transition_multipole_rank, transition_multipole_type
        use radial_quadrature_workspace, only: integration_last_index, radial_workspace_a, radial_workspace_b
        use radial_wavefunctions, only: final_radial_orbitals, initial_radial_orbitals
        use relativistic_three_j, only: relativistic_three_j_value
        use radial_quadrature, only: integrate_radial_grid
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: first_orbital,second_orbital
        real(real64), intent(out) :: coulomb_element, babushkin_element, magnetic_element

        ! Local declarations
        integer :: initial_two_j, final_two_j, phase_exponent, initial_kappa, final_kappa, radial_index, upper_bessel_order, &
            lower_bessel_order
        real(real64) :: eps, gauge_correction, initial_two_j_real, final_two_j_real, angular_phase, angular_prefactor, &
            multipole_rank_real, next_multipole_rank_real, initial_kappa_real, final_kappa_real, &
            upper_order_coulomb_scale, lower_order_coulomb_scale, upper_order_cross_sum_factor, &
                & upper_order_cross_diff_factor, lower_order_cross_sum_factor, lower_order_cross_diff_factor, &
                    integrated_radial_value, cjl, cip

        eps = 1.0e-10_real64
        magnetic_element = 0.0_real64
        coulomb_element = 0.0_real64
        gauge_correction = 0.0_real64
        babushkin_element = 0.0_real64
        ! Apply the reduced angular factor and its phase to the radial terms.
        initial_two_j = orbital_two_j(first_orbital)
        final_two_j = orbital_two_j(second_orbital)
        initial_two_j_real = real(initial_two_j, kind=real64)
        final_two_j_real = real(final_two_j, kind=real64)
        angular_phase = 1.0_real64
        phase_exponent = (initial_two_j + 1)/2 + final_two_j
        if (mod(phase_exponent,2) /= 0) angular_phase = -angular_phase
        initial_kappa = orbital_kappa(first_orbital)
        final_kappa = orbital_kappa(second_orbital)
        angular_prefactor = angular_phase*sqrt(final_two_j_real + 1.0_real64)*relativistic_three_j_value(final_kappa, &
            transition_multipole_rank,initial_kappa)
        multipole_rank_real = real(transition_multipole_rank, kind=real64)
        next_multipole_rank_real = multipole_rank_real + 1.0_real64
        initial_kappa_real = real(initial_kappa, kind=real64)
        final_kappa_real = real(final_kappa, kind=real64)
        ! Integrate over the common radial support of the mapped initial and final orbitals.
        integration_last_index = min(initial_radial_orbitals%last_grid_index(merged_to_initial_orbital_index(first_orbital)), &
            final_radial_orbitals%last_grid_index(merged_to_final_orbital_index(second_orbital)))
        if (transition_multipole_type == 0) then
            if (abs(angular_prefactor) > eps) then
                ! Form the cross-component sum and difference and the same-component sum for the electric gauges.
                do radial_index = 1, radial_point_count
                    radial_workspace_b(radial_index) = initial_radial_orbitals%large_components(radial_index, &
                        merged_to_initial_orbital_index(first_orbital))*final_radial_orbitals%small_components(radial_index, &
                        merged_to_final_orbital_index(second_orbital)) + initial_radial_orbitals%small_components(radial_index, &
                        merged_to_initial_orbital_index(first_orbital))*&
                        final_radial_orbitals%large_components(radial_index,merged_to_final_orbital_index(second_orbital))
                    cross_component_product_difference(radial_index) = initial_radial_orbitals%large_components(radial_index, &
                        merged_to_initial_orbital_index(first_orbital))* &
                        final_radial_orbitals%small_components(radial_index,merged_to_final_orbital_index(second_orbital)) - &
                        initial_radial_orbitals%small_components(radial_index,merged_to_initial_orbital_index(first_orbital))*&
                        final_radial_orbitals%large_components(radial_index,merged_to_final_orbital_index(second_orbital))
                    radial_workspace_b(radial_index) = radial_workspace_b(radial_index)*speed_of_light_au/vacuum_speed_of_light_au
                    cross_component_product_difference(radial_index) = cross_component_product_difference(radial_index)* &
                        speed_of_light_au/vacuum_speed_of_light_au
                    same_component_product_sum(radial_index) = initial_radial_orbitals%large_components(radial_index, &
                        merged_to_initial_orbital_index(first_orbital))* &
                        final_radial_orbitals%large_components(radial_index,merged_to_final_orbital_index(second_orbital)) + &
                        initial_radial_orbitals%small_components(radial_index,merged_to_initial_orbital_index(first_orbital))*&
                        final_radial_orbitals%small_components(radial_index,merged_to_final_orbital_index(second_orbital))* &
                            (speed_of_light_au/vacuum_speed_of_light_au)**2
                end do
                upper_bessel_order = transition_multipole_rank + 1
                lower_bessel_order = transition_multipole_rank - 1
                ! Calculate Coulomb coefficients
                upper_order_coulomb_scale = sqrt(multipole_rank_real/next_multipole_rank_real)
                lower_order_coulomb_scale = -sqrt(next_multipole_rank_real/multipole_rank_real)
                upper_order_cross_sum_factor = upper_order_coulomb_scale*(initial_kappa_real - final_kappa_real)
                upper_order_cross_diff_factor = upper_order_coulomb_scale*next_multipole_rank_real
                lower_order_cross_sum_factor = lower_order_coulomb_scale*(initial_kappa_real - final_kappa_real)
                lower_order_cross_diff_factor = -lower_order_coulomb_scale*multipole_rank_real
                ! Tabulate Coulomb integrand
                radial_workspace_a(1) = 0.0_real64
                radial_workspace_a(2:integration_last_index) = &
                    radial_grid_derivative(2:integration_last_index)*(transition_spherical_bessel_values(2:integration_last_index, &
                    3)*(upper_order_cross_sum_factor*radial_workspace_b(2:integration_last_index)+upper_order_cross_diff_factor* &
                        cross_component_product_difference(2:integration_last_index)&
                    )+transition_spherical_bessel_values(2:integration_last_index,1)*(lower_order_cross_sum_factor* &
                        radial_workspace_b(2:integration_last_index)+lower_order_cross_diff_factor* &
                        cross_component_product_difference(2:integration_last_index)))
                call integrate_radial_grid (integrated_radial_value)
                coulomb_element = angular_prefactor*integrated_radial_value
                ! Calculate gauge dependent coefficients
                cjl = -(multipole_rank_real + next_multipole_rank_real)
                cip = initial_kappa_real - final_kappa_real
                ! The gauge correction combines orders L-1, L and L+1 to obtain the Babushkin element.
                radial_workspace_a(1) = 0.0_real64
                radial_workspace_a(2:integration_last_index) = &
                    radial_grid_derivative(2:integration_last_index)* &
                        (transition_spherical_bessel_values(2:integration_last_index,2)*(cjl* &
                        same_component_product_sum(2:integration_last_index))+ &
                    transition_spherical_bessel_values(2:integration_last_index,3)*(cip&
                    *radial_workspace_b(2:integration_last_index)+next_multipole_rank_real* &
                        cross_component_product_difference(2:integration_last_index))+ &
                        transition_spherical_bessel_values(2:integration_last_index, &
                        1)*(cip*radial_workspace_b(2:integration_last_index)-multipole_rank_real* &
                            cross_component_product_difference(2:integration_last_index&
                    )))
                ! Print gauge dependent integrand if requested
                call integrate_radial_grid (integrated_radial_value)
                gauge_correction = angular_prefactor*integrated_radial_value
                babushkin_element = coulomb_element + sqrt(next_multipole_rank_real/multipole_rank_real)*gauge_correction
                ! Print Coulomb and gauge dependent integrals if requested
                ! Calculate the contibutions from various terms if requested
            end if
        else
            ! The magnetic term uses the cross-component sum and j_L.
            if (abs(angular_prefactor) > eps) then
                radial_workspace_a(1) = 0.0_real64
                do radial_index = 2, integration_last_index
                    radial_workspace_a(radial_index) = (initial_radial_orbitals%large_components(radial_index, &
                        merged_to_initial_orbital_index(first_orbital))*final_radial_orbitals%small_components(radial_index, &
                        merged_to_final_orbital_index(second_orbital))+initial_radial_orbitals%small_components(radial_index, &
                        merged_to_initial_orbital_index(first_orbital))*&
                        final_radial_orbitals%large_components(radial_index,merged_to_final_orbital_index(second_orbital)))* &
                            transition_spherical_bessel_values(radial_index,2)* &
                            radial_grid_derivative(radial_index) &
                        & *speed_of_light_au/vacuum_speed_of_light_au
                end do
                call integrate_radial_grid (integrated_radial_value)
                magnetic_element = -integrated_radial_value*(multipole_rank_real + next_multipole_rank_real)* &
                    (initial_kappa_real + final_kappa_real)*angular_prefactor/sqrt(multipole_rank_real*next_multipole_rank_real)
            end if
        end if
    end subroutine single_particle_transition_element
end module single_particle_transition_element_interface
