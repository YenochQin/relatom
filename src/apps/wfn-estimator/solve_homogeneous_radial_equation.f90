! Solve the homogeneous radial Dirac equation for the initial-orbital estimate.
module solve_homogeneous_radial_equation_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: solve_homogeneous_radial_equation
contains

    ! Match inward and outward solutions in the potential tabulated in orbital_y_potential.
    subroutine solve_homogeneous_radial_equation(orbital_index, solve_failed)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
        use coulomb_parameters, only: coupling_from_inverse, coulomb_exponent
        use relativistic_parameters, only: relativity
        use atomic_calculation_state, only: working_tolerance, nuclear_charge
        use radial_grid_state, only: radial_point_count, radial_grid_derivative
        use orbital_csf_basis, only: orbital_energy_parameters, orbital_kappa, orbital_principal_n
        use radial_potential, only: orbital_y_potential
        use radial_quadrature_workspace, only: radial_workspace_a, integration_last_index
        use radial_wavefunctions, only: orbitals => current_radial_orbitals
        use radial_dirac_coefficients, only: calculate_radial_dirac_coefficients
        use radial_origin_solution, only: solve_radial_origin

        ! Procedure interfaces
        use integrate_homogeneous_radial_segment_interface, only: integrate_homogeneous_radial_segment
        use integrate_radial_tail_interface, only: integrate_radial_tail

        ! Module dependencies
        use radial_node_count, only: count_radial_nodes
        use radial_quadrature, only: integrate_radial_grid
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: orbital_index
        logical , intent(out) :: solve_failed

        ! Local declarations
        integer :: principal_quantum_number, kappa, absolute_kappa, orbital_angular_momentum, &
            target_node_count, relativistic_radial_quantum_number, computed_node_count
        character(32) :: match_reason
        integer :: matching_iteration_index, matching_grid_index, radial_equation_type, segment_start_grid_index, tail_grid_index
        real(real64) :: radial_matching_tolerance, speed_of_light_squared, twice_rest_energy, inverse_speed_of_light, &
            absolute_kappa_as_real, kappa_squared, charge_over_speed_of_light, coulomb_origin_exponent, &
            coulomb_energy_over_rest_energy, lower_binding_energy_bound, upper_binding_energy_bound, &
            orbital_energy_correction, trial_orbital_energy_parameter
        real(real64) :: small_component_origin_coefficient, outward_large_at_match, outward_small_at_match, &
            inward_large_at_match, inward_small_at_match, inward_solution_scale, first_oscillation_sign, &
            radial_norm_squared, small_component_matching_residual, normalization_factor

        integer, parameter :: max_matching_iterations = 75
        ! Set the relative tolerance for matching the small component.
        radial_matching_tolerance = working_tolerance*0.1e00_real64
        ! The target node count of the large component is n - l - 1.
        principal_quantum_number = orbital_principal_n(orbital_index)
        kappa = orbital_kappa(orbital_index)
        absolute_kappa = abs(kappa)
        if (kappa < 0) then
            orbital_angular_momentum = absolute_kappa - 1
        else
            orbital_angular_momentum = absolute_kappa
        end if
        target_node_count = principal_quantum_number - orbital_angular_momentum - 1
        ! Bracket the positive binding energy using the outer and near-nucleus Coulomb limits.
        speed_of_light_squared = relativity%speed_of_light_squared()
        twice_rest_energy = relativity%twice_speed_of_light_squared(square_first=.true.)
        inverse_speed_of_light = relativity%inverse_speed_of_light_au()
        relativistic_radial_quantum_number = principal_quantum_number - absolute_kappa
        absolute_kappa_as_real = real(absolute_kappa, kind=real64)
        kappa_squared = absolute_kappa_as_real*absolute_kappa_as_real
        charge_over_speed_of_light = coupling_from_inverse(orbital_y_potential(radial_point_count), inverse_speed_of_light)
        if (charge_over_speed_of_light < absolute_kappa_as_real) then
            coulomb_origin_exponent = coulomb_exponent(kappa_squared, &
                charge_over_speed_of_light*charge_over_speed_of_light)
            coulomb_energy_over_rest_energy = 1.0_real64/sqrt(1.0_real64 + &
                (charge_over_speed_of_light/(coulomb_origin_exponent + relativistic_radial_quantum_number + 0.5_real64))**2)
            lower_binding_energy_bound = (1.0_real64 - coulomb_energy_over_rest_energy)*speed_of_light_squared
        else
            lower_binding_energy_bound = 0.25_real64*speed_of_light_squared/real(principal_quantum_number* &
                principal_quantum_number, kind=real64)
        end if
        charge_over_speed_of_light = coupling_from_inverse(nuclear_charge, inverse_speed_of_light)
        if (charge_over_speed_of_light < absolute_kappa_as_real) then
            coulomb_origin_exponent = coulomb_exponent(kappa_squared, &
                charge_over_speed_of_light*charge_over_speed_of_light)
            coulomb_energy_over_rest_energy = 1.0_real64/sqrt(1.0_real64 + &
                (charge_over_speed_of_light/(coulomb_origin_exponent + relativistic_radial_quantum_number))**2)
            orbital_energy_parameters(orbital_index) = (1.0_real64 - coulomb_energy_over_rest_energy)*speed_of_light_squared
        else
            orbital_energy_parameters(orbital_index) = speed_of_light_squared
        end if
        if (charge_over_speed_of_light < absolute_kappa_as_real) then
            coulomb_origin_exponent = coulomb_exponent(kappa_squared, &
                charge_over_speed_of_light*charge_over_speed_of_light)
            coulomb_energy_over_rest_energy = 1.0_real64/sqrt(1.0_real64 + &
                (charge_over_speed_of_light/(coulomb_origin_exponent + relativistic_radial_quantum_number - 0.5_real64))**2)
            upper_binding_energy_bound = (1.0_real64 - coulomb_energy_over_rest_energy)*speed_of_light_squared
        else
            upper_binding_energy_bound = twice_rest_energy
        end if
        orbital_energy_correction = 0.0_real64
        solve_failed = .false.
        matching_iteration_index = -1
        do
            matching_iteration_index = matching_iteration_index + 1
            if (matching_iteration_index > max_matching_iterations) then
                solve_failed = .true.
                return
            end if
            ! Use the midpoint when the proposed energy falls outside the bracket.
            trial_orbital_energy_parameter = orbital_energy_parameters(orbital_index) + orbital_energy_correction
            if (trial_orbital_energy_parameter > lower_binding_energy_bound .and. &
                trial_orbital_energy_parameter < upper_binding_energy_bound) then
                orbital_energy_parameters(orbital_index) = trial_orbital_energy_parameter
            else
                orbital_energy_parameters(orbital_index) = 0.5_real64*(lower_binding_energy_bound + upper_binding_energy_bound)
            end if
            ! The decaying bound-state tail requires a finite binding energy between 0 and 2c².
            if (.not.ieee_is_finite(orbital_energy_parameters(orbital_index)) .or. &
                orbital_energy_parameters(orbital_index)<=0.0_real64 .or. orbital_energy_parameters(orbital_index) &
                & >=twice_rest_energy) then
                solve_failed = .true.
                return
            end if
            ! Recompute the Dirac coefficients and matching point for each trial energy.
            call calculate_radial_dirac_coefficients(orbital_index,matching_grid_index,match_reason)
            if (match_reason/="") then
                write(*,'(a,i0,a,i0,2a)') "Estimator match failure index=",orbital_index, &
                    " point=",matching_grid_index," reason=",trim(match_reason)
                solve_failed = .true.
                return
            end if
            radial_equation_type = 1
            call solve_radial_origin (orbital_index, radial_equation_type, orbitals%origin_parameters(orbital_index), &
                & orbitals%large_components(:, &
                & orbital_index), small_component_origin_coefficient, &
                & orbitals%small_components(:,orbital_index), initial_estimate=.true.)
            segment_start_grid_index = 6
            call integrate_homogeneous_radial_segment (orbital_index, segment_start_grid_index, matching_grid_index, &
                orbitals%large_components(:,orbital_index), orbitals%small_components(:,orbital_index))
            outward_large_at_match = orbitals%large_components(matching_grid_index,orbital_index)
            outward_small_at_match = orbitals%small_components(matching_grid_index,orbital_index)
            call integrate_radial_tail (orbital_index, orbitals%large_components(:,orbital_index), orbitals%small_components(:, &
                & orbital_index), matching_grid_index, integration_last_index)
            segment_start_grid_index = integration_last_index
            call integrate_homogeneous_radial_segment (orbital_index, segment_start_grid_index, matching_grid_index, &
                orbitals%large_components(:,orbital_index), orbitals%small_components(:,orbital_index))
            inward_large_at_match = orbitals%large_components(matching_grid_index,orbital_index)
            inward_small_at_match = orbitals%small_components(matching_grid_index,orbital_index)
            ! Scale the inward solution so the large components agree at the matching point.
            inward_solution_scale = outward_large_at_match/inward_large_at_match
            orbitals%large_components(matching_grid_index:radial_point_count,orbital_index) = &
                orbitals%large_components(matching_grid_index:radial_point_count,orbital_index)*inward_solution_scale
            orbitals%small_components(matching_grid_index:radial_point_count,orbital_index) = &
                orbitals%small_components(matching_grid_index:radial_point_count,orbital_index)*inward_solution_scale
            call count_radial_nodes (orbitals%large_components(:,orbital_index), integration_last_index, &
                computed_node_count, first_oscillation_sign)
            ! Update the energy bracket until the solution has the target node count.
            if (computed_node_count > target_node_count) then
                lower_binding_energy_bound = orbital_energy_parameters(orbital_index)
                orbital_energy_correction = 0.5_real64*(upper_binding_energy_bound - lower_binding_energy_bound)
                cycle
            else if (computed_node_count < target_node_count) then
                upper_binding_energy_bound = orbital_energy_parameters(orbital_index)
                orbital_energy_correction = -0.5_real64*(upper_binding_energy_bound - lower_binding_energy_bound)
                cycle
            end if
            ! Integrate P² + Q² over radius using the grid Jacobian.
            radial_workspace_a(1) = 0.0_real64
            radial_workspace_a(2:radial_point_count) = (orbitals%large_components(2:radial_point_count,orbital_index)**2+ &
                & orbitals%small_components(2:radial_point_count,orbital_index)**2)*radial_grid_derivative(2:radial_point_count)
            integration_last_index = radial_point_count
            call integrate_radial_grid (radial_norm_squared)
            if (.not.ieee_is_finite(radial_norm_squared) .or. radial_norm_squared<=0.0_real64) then
                solve_failed = .true.
                return
            end if
            ! Use the remaining small-component mismatch to correct the trial energy.
            inward_small_at_match = inward_small_at_match*inward_solution_scale
            small_component_matching_residual = inward_small_at_match - outward_small_at_match
            if (.not.ieee_is_finite(small_component_matching_residual) .or. &
                .not.ieee_is_finite(outward_small_at_match)) then
                solve_failed = .true.
                return
            end if
            if (abs(small_component_matching_residual) > radial_matching_tolerance*abs(outward_small_at_match)) then
                orbital_energy_correction =  &
                    relativity%speed_of_light_au*orbitals%large_components(matching_grid_index,orbital_index)* &
                    & small_component_matching_residual/radial_norm_squared
                if (.not.ieee_is_finite(orbital_energy_correction)) then
                    solve_failed = .true.
                    return
                end if
                ! Clip the revised bound at the current energy to avoid crossing it.
                ! If the corrected trial lies outside the new bracket, the next iteration bisects the bracket.
                if (orbital_energy_correction < 0.0_real64) then
                    upper_binding_energy_bound = max(orbital_energy_parameters(orbital_index), &
                        upper_binding_energy_bound*(1.0_real64 - 0.2e00_real64* &
                        & abs(orbital_energy_correction/ &
                        & orbital_energy_parameters(orbital_index))))
                else
                    lower_binding_energy_bound = min(orbital_energy_parameters(orbital_index), &
                        lower_binding_energy_bound*(1.0_real64 + 0.2e00_real64* &
                        & abs(orbital_energy_correction/ &
                        & orbital_energy_parameters(orbital_index))))
                end if
                orbitals%origin_parameters(orbital_index) = orbitals%origin_parameters(orbital_index)/sqrt(radial_norm_squared)
                cycle
            end if
            exit
        end do
        ! Normalize the radial components and the leading coefficient at the origin.
        normalization_factor = 1.0_real64/sqrt(radial_norm_squared)
        orbitals%origin_parameters(orbital_index) = orbitals%origin_parameters(orbital_index)*normalization_factor
        orbitals%large_components(:radial_point_count,orbital_index) = orbitals%large_components(:radial_point_count, &
            & orbital_index)*normalization_factor
        orbitals%small_components(:radial_point_count,orbital_index) = orbitals%small_components(:radial_point_count, &
            & orbital_index)*normalization_factor
        ! Trim the tail where the large component falls below the matching tolerance.
        tail_grid_index = radial_point_count + 1
        do
            tail_grid_index = tail_grid_index - 1
            if (abs(orbitals%large_components(tail_grid_index,orbital_index)) < radial_matching_tolerance) then
                orbitals%large_components(tail_grid_index,orbital_index) = 0.0_real64
                orbitals%small_components(tail_grid_index,orbital_index) = 0.0_real64
            else
                orbitals%last_grid_index(orbital_index) = tail_grid_index
                exit
            end if
        end do
        return
    end subroutine solve_homogeneous_radial_equation
end module solve_homogeneous_radial_equation_interface
