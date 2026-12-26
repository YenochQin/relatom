! Propagate the homogeneous radial Dirac solution along a segment of the grid.
module integrate_homogeneous_radial_segment_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: integrate_homogeneous_radial_segment
contains

    ! Use the stepping scheme of Sienkiewicz and Baylis, J. Phys. B 20 (1987), 5145–5156, p. 5155.
    subroutine integrate_homogeneous_radial_segment(orbital_index, first_radial_index, last_radial_index, &
        & large_component_values, small_component_values)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use grasp_parameters, only: max_radial_points
        use radial_grid_state, only: radial_derivative_over_radius, transformed_grid_step
        use radial_equation_coefficients, only: large_equation_coefficients, small_equation_coefficients
        use orbital_csf_basis, only: orbital_kappa
        use radial_stepping_coefficients, only: starting_step_weights
        implicit none (type, external)

        ! Arguments
        integer , intent(in) :: orbital_index
        integer , intent(in) :: first_radial_index
        integer , intent(in) :: last_radial_index
        real(real64) , intent(inout) :: large_component_values(max_radial_points)
        real(real64) , intent(inout) :: small_component_values(max_radial_points)

        ! Local constants
        ! Weight the current and three preceding P and Q values in the direction of integration.
        real(real64), parameter :: current_value_weight = -0.50_real64
        real(real64), parameter :: one_step_back_value_weight = 0.50_real64
        real(real64), parameter :: two_steps_back_value_weight = 0.75_real64
        real(real64), parameter :: three_steps_back_value_weight = 0.25_real64

        ! Local declarations
        integer :: grid_index_difference, sample_grid_index, current_grid_index, next_outer_grid_index, next_inner_grid_index
        logical :: integrate_outward
        real(real64) :: twice_inverse_grid_step, twice_next_derivative_weight_factor, kappa, weighted_step_times_kappa
        real(real64) :: diagonal_derivative_coefficient, weighted_next_diagonal

        ! The next-point derivative weight is dimensionless. Known-point weights include the transformed grid step.
        real(real64) :: next_derivative_weight_factor, current_derivative_weight
        real(real64) :: one_step_back_derivative_weight, two_steps_back_derivative_weight
        real(real64) :: three_steps_back_derivative_weight, four_steps_back_derivative_weight

        ! Inner and outer samples have smaller and larger grid indices, respectively.
        ! Derivatives are with respect to the transformed radial coordinate.
        real(real64) :: current_large, current_small, current_large_derivative, current_small_derivative
        real(real64) :: large_inner_1, large_inner_2, large_inner_3, large_inner_4
        real(real64) :: small_inner_1, small_inner_2, small_inner_3, small_inner_4
        real(real64) :: large_derivative_inner_1, large_derivative_inner_2, large_derivative_inner_3, large_derivative_inner_4
        real(real64) :: small_derivative_inner_1, small_derivative_inner_2, small_derivative_inner_3, small_derivative_inner_4
        real(real64) :: large_outer_1, large_outer_2, large_outer_3, large_outer_4
        real(real64) :: small_outer_1, small_outer_2, small_outer_3, small_outer_4
        real(real64) :: large_derivative_outer_1, large_derivative_outer_2, large_derivative_outer_3, large_derivative_outer_4
        real(real64) :: small_derivative_outer_1, small_derivative_outer_2, small_derivative_outer_3, small_derivative_outer_4

        ! The next grid point is obtained by solving a coupled two-by-two system for P and Q.
        real(real64) :: outward_large_rhs, outward_small_rhs, inward_large_rhs, inward_small_rhs
        real(real64) :: outward_large_diagonal, outward_small_diagonal, inward_large_diagonal, inward_small_diagonal
        real(real64) :: outward_large_coupling, outward_small_coupling, inward_large_coupling, inward_small_coupling
        real(real64) :: step_matrix_determinant, inverse_step_matrix_determinant

        next_derivative_weight_factor = starting_step_weights(1)
        current_derivative_weight = starting_step_weights(2)
        one_step_back_derivative_weight = starting_step_weights(3)
        two_steps_back_derivative_weight = starting_step_weights(4)
        three_steps_back_derivative_weight = starting_step_weights(5)
        four_steps_back_derivative_weight = starting_step_weights(6)
        twice_inverse_grid_step = 2.0_real64/transformed_grid_step
        twice_next_derivative_weight_factor = 2.0_real64*next_derivative_weight_factor
        ! The order of the endpoint indices sets the integration direction.
        grid_index_difference = last_radial_index - first_radial_index
        if (grid_index_difference > 0) then
            integrate_outward = .true.
        else if (grid_index_difference == 0) then
            return
        else if (grid_index_difference < 0) then
            integrate_outward = .false.
        end if
        kappa = real(orbital_kappa(orbital_index), kind=real64)
        weighted_step_times_kappa = next_derivative_weight_factor*kappa*transformed_grid_step
        if (integrate_outward) then
            ! Seed the outward recurrence from the starting point and four inner samples.
            sample_grid_index = first_radial_index
            current_large = large_component_values(sample_grid_index)
            current_small = small_component_values(sample_grid_index)
            diagonal_derivative_coefficient = kappa*radial_derivative_over_radius(sample_grid_index)
            current_large_derivative = (-diagonal_derivative_coefficient*current_large) &
                - twice_inverse_grid_step*large_equation_coefficients(sample_grid_index)*current_small
            current_small_derivative = diagonal_derivative_coefficient*current_small &
                - twice_inverse_grid_step*small_equation_coefficients(sample_grid_index)*current_large
            sample_grid_index = sample_grid_index - 1
            large_inner_1 = large_component_values(sample_grid_index)
            small_inner_1 = small_component_values(sample_grid_index)
            diagonal_derivative_coefficient = kappa*radial_derivative_over_radius(sample_grid_index)
            large_derivative_inner_1 = (-diagonal_derivative_coefficient*large_inner_1) &
                - twice_inverse_grid_step*large_equation_coefficients(sample_grid_index)*small_inner_1
            small_derivative_inner_1 = diagonal_derivative_coefficient*small_inner_1 &
                - twice_inverse_grid_step*small_equation_coefficients(sample_grid_index)*large_inner_1
            sample_grid_index = sample_grid_index - 1
            large_inner_2 = large_component_values(sample_grid_index)
            small_inner_2 = small_component_values(sample_grid_index)
            diagonal_derivative_coefficient = kappa*radial_derivative_over_radius(sample_grid_index)
            large_derivative_inner_2 = (-diagonal_derivative_coefficient*large_inner_2) &
                - twice_inverse_grid_step*large_equation_coefficients(sample_grid_index)*small_inner_2
            small_derivative_inner_2 = diagonal_derivative_coefficient*small_inner_2 &
                - twice_inverse_grid_step*small_equation_coefficients(sample_grid_index)*large_inner_2
            sample_grid_index = sample_grid_index - 1
            large_inner_3 = large_component_values(sample_grid_index)
            small_inner_3 = small_component_values(sample_grid_index)
            diagonal_derivative_coefficient = kappa*radial_derivative_over_radius(sample_grid_index)
            large_derivative_inner_3 = (-diagonal_derivative_coefficient*large_inner_3) &
                - twice_inverse_grid_step*large_equation_coefficients(sample_grid_index)*small_inner_3
            small_derivative_inner_3 = diagonal_derivative_coefficient*small_inner_3 &
                - twice_inverse_grid_step*small_equation_coefficients(sample_grid_index)*large_inner_3
            sample_grid_index = sample_grid_index - 1
            large_inner_4 = large_component_values(sample_grid_index)
            small_inner_4 = small_component_values(sample_grid_index)
            diagonal_derivative_coefficient = kappa*radial_derivative_over_radius(sample_grid_index)
            large_derivative_inner_4 = (-diagonal_derivative_coefficient*large_inner_4) &
                - twice_inverse_grid_step*large_equation_coefficients(sample_grid_index)*small_inner_4
            small_derivative_inner_4 = diagonal_derivative_coefficient*small_inner_4 &
                - twice_inverse_grid_step*small_equation_coefficients(sample_grid_index)*large_inner_4
            current_grid_index = first_radial_index - 1
            do
                current_grid_index = current_grid_index + 1
                outward_large_rhs = current_value_weight*current_large + one_step_back_value_weight*large_inner_1 &
                    + two_steps_back_value_weight*large_inner_2 + three_steps_back_value_weight*large_inner_3 &
                    + current_derivative_weight*current_large_derivative &
                    + one_step_back_derivative_weight*large_derivative_inner_1 &
                    + two_steps_back_derivative_weight*large_derivative_inner_2 &
                    + three_steps_back_derivative_weight*large_derivative_inner_3 &
                    + four_steps_back_derivative_weight*large_derivative_inner_4
                outward_small_rhs = current_value_weight*current_small + one_step_back_value_weight*small_inner_1 &
                    + two_steps_back_value_weight*small_inner_2 + three_steps_back_value_weight*small_inner_3 &
                    + current_derivative_weight*current_small_derivative &
                    + one_step_back_derivative_weight*small_derivative_inner_1 &
                    + two_steps_back_derivative_weight*small_derivative_inner_2 &
                    + three_steps_back_derivative_weight*small_derivative_inner_3 &
                    + four_steps_back_derivative_weight*small_derivative_inner_4
                next_outer_grid_index = current_grid_index + 1
                weighted_next_diagonal = weighted_step_times_kappa*radial_derivative_over_radius(next_outer_grid_index)
                outward_large_diagonal = 1.0_real64 + weighted_next_diagonal
                outward_small_diagonal = 1.0_real64 - weighted_next_diagonal
                outward_large_coupling = twice_next_derivative_weight_factor*large_equation_coefficients(next_outer_grid_index)
                outward_small_coupling = twice_next_derivative_weight_factor*small_equation_coefficients(next_outer_grid_index)
                step_matrix_determinant = outward_large_diagonal*outward_small_diagonal &
                    - outward_small_coupling*outward_large_coupling
                inverse_step_matrix_determinant = 1.0_real64/step_matrix_determinant
                large_outer_1 = (outward_small_diagonal*outward_large_rhs - outward_large_coupling*outward_small_rhs) &
                    *inverse_step_matrix_determinant
                small_outer_1 = (outward_large_diagonal*outward_small_rhs - outward_small_coupling*outward_large_rhs) &
                    *inverse_step_matrix_determinant
                large_component_values(next_outer_grid_index) = large_outer_1
                small_component_values(next_outer_grid_index) = small_outer_1
                if (next_outer_grid_index >= last_radial_index) exit
                large_derivative_inner_4 = large_derivative_inner_3
                small_derivative_inner_4 = small_derivative_inner_3
                large_inner_3 = large_inner_2
                small_inner_3 = small_inner_2
                large_derivative_inner_3 = large_derivative_inner_2
                small_derivative_inner_3 = small_derivative_inner_2
                large_inner_2 = large_inner_1
                small_inner_2 = small_inner_1
                large_derivative_inner_2 = large_derivative_inner_1
                small_derivative_inner_2 = small_derivative_inner_1
                large_inner_1 = current_large
                small_inner_1 = current_small
                large_derivative_inner_1 = current_large_derivative
                small_derivative_inner_1 = current_small_derivative
                current_large = large_outer_1
                current_small = small_outer_1
                diagonal_derivative_coefficient = kappa*radial_derivative_over_radius(next_outer_grid_index)
                current_large_derivative = (-diagonal_derivative_coefficient*current_large) &
                    - twice_inverse_grid_step*large_equation_coefficients(next_outer_grid_index)*current_small
                current_small_derivative = diagonal_derivative_coefficient*current_small &
                    - twice_inverse_grid_step*small_equation_coefficients(next_outer_grid_index)*current_large
            end do
        else
            ! Seed the inward recurrence from the starting point and four outer samples.
            sample_grid_index = first_radial_index
            current_large = large_component_values(sample_grid_index)
            current_small = small_component_values(sample_grid_index)
            diagonal_derivative_coefficient = kappa*radial_derivative_over_radius(sample_grid_index)
            current_large_derivative = (-diagonal_derivative_coefficient*current_large) &
                - twice_inverse_grid_step*large_equation_coefficients(sample_grid_index)*current_small
            current_small_derivative = diagonal_derivative_coefficient*current_small &
                - twice_inverse_grid_step*small_equation_coefficients(sample_grid_index)*current_large
            sample_grid_index = sample_grid_index + 1
            large_outer_1 = large_component_values(sample_grid_index)
            small_outer_1 = small_component_values(sample_grid_index)
            diagonal_derivative_coefficient = kappa*radial_derivative_over_radius(sample_grid_index)
            large_derivative_outer_1 = (-diagonal_derivative_coefficient*large_outer_1) &
                - twice_inverse_grid_step*large_equation_coefficients(sample_grid_index)*small_outer_1
            small_derivative_outer_1 = diagonal_derivative_coefficient*small_outer_1 &
                - twice_inverse_grid_step*small_equation_coefficients(sample_grid_index)*large_outer_1
            sample_grid_index = sample_grid_index + 1
            large_outer_2 = large_component_values(sample_grid_index)
            small_outer_2 = small_component_values(sample_grid_index)
            diagonal_derivative_coefficient = kappa*radial_derivative_over_radius(sample_grid_index)
            large_derivative_outer_2 = (-diagonal_derivative_coefficient*large_outer_2) &
                - twice_inverse_grid_step*large_equation_coefficients(sample_grid_index)*small_outer_2
            small_derivative_outer_2 = diagonal_derivative_coefficient*small_outer_2 &
                - twice_inverse_grid_step*small_equation_coefficients(sample_grid_index)*large_outer_2
            sample_grid_index = sample_grid_index + 1
            large_outer_3 = large_component_values(sample_grid_index)
            small_outer_3 = small_component_values(sample_grid_index)
            diagonal_derivative_coefficient = kappa*radial_derivative_over_radius(sample_grid_index)
            large_derivative_outer_3 = (-diagonal_derivative_coefficient*large_outer_3) &
                - twice_inverse_grid_step*large_equation_coefficients(sample_grid_index)*small_outer_3
            small_derivative_outer_3 = diagonal_derivative_coefficient*small_outer_3 &
                - twice_inverse_grid_step*small_equation_coefficients(sample_grid_index)*large_outer_3
            sample_grid_index = sample_grid_index + 1
            large_outer_4 = large_component_values(sample_grid_index)
            small_outer_4 = small_component_values(sample_grid_index)
            diagonal_derivative_coefficient = kappa*radial_derivative_over_radius(sample_grid_index)
            large_derivative_outer_4 = (-diagonal_derivative_coefficient*large_outer_4) &
                - twice_inverse_grid_step*large_equation_coefficients(sample_grid_index)*small_outer_4
            small_derivative_outer_4 = diagonal_derivative_coefficient*small_outer_4 &
                - twice_inverse_grid_step*small_equation_coefficients(sample_grid_index)*large_outer_4
            current_grid_index = first_radial_index + 1
            do
                current_grid_index = current_grid_index - 1
                inward_large_rhs = current_value_weight*current_large + one_step_back_value_weight*large_outer_1 &
                    + two_steps_back_value_weight*large_outer_2 + three_steps_back_value_weight*large_outer_3 &
                    - current_derivative_weight*current_large_derivative &
                    - one_step_back_derivative_weight*large_derivative_outer_1 &
                    - two_steps_back_derivative_weight*large_derivative_outer_2 &
                    - three_steps_back_derivative_weight*large_derivative_outer_3 &
                    - four_steps_back_derivative_weight*large_derivative_outer_4
                inward_small_rhs = current_value_weight*current_small + one_step_back_value_weight*small_outer_1 &
                    + two_steps_back_value_weight*small_outer_2 + three_steps_back_value_weight*small_outer_3 &
                    - current_derivative_weight*current_small_derivative &
                    - one_step_back_derivative_weight*small_derivative_outer_1 &
                    - two_steps_back_derivative_weight*small_derivative_outer_2 &
                    - three_steps_back_derivative_weight*small_derivative_outer_3 &
                    - four_steps_back_derivative_weight*small_derivative_outer_4
                next_inner_grid_index = current_grid_index - 1
                weighted_next_diagonal = weighted_step_times_kappa*radial_derivative_over_radius(next_inner_grid_index)
                inward_small_diagonal = 1.0_real64 + weighted_next_diagonal
                inward_large_diagonal = 1.0_real64 - weighted_next_diagonal
                inward_large_coupling = twice_next_derivative_weight_factor*large_equation_coefficients(next_inner_grid_index)
                inward_small_coupling = twice_next_derivative_weight_factor*small_equation_coefficients(next_inner_grid_index)
                step_matrix_determinant = inward_small_diagonal*inward_large_diagonal - inward_small_coupling*inward_large_coupling
                inverse_step_matrix_determinant = 1.0_real64/step_matrix_determinant
                large_inner_1 = (inward_small_diagonal*inward_large_rhs + inward_large_coupling*inward_small_rhs) &
                    *inverse_step_matrix_determinant
                small_inner_1 = (inward_large_diagonal*inward_small_rhs + inward_small_coupling*inward_large_rhs) &
                    *inverse_step_matrix_determinant
                large_component_values(next_inner_grid_index) = large_inner_1
                small_component_values(next_inner_grid_index) = small_inner_1
                if (next_inner_grid_index <= last_radial_index) exit
                large_derivative_outer_4 = large_derivative_outer_3
                small_derivative_outer_4 = small_derivative_outer_3
                large_outer_3 = large_outer_2
                small_outer_3 = small_outer_2
                large_derivative_outer_3 = large_derivative_outer_2
                small_derivative_outer_3 = small_derivative_outer_2
                large_outer_2 = large_outer_1
                small_outer_2 = small_outer_1
                large_derivative_outer_2 = large_derivative_outer_1
                small_derivative_outer_2 = small_derivative_outer_1
                large_outer_1 = current_large
                small_outer_1 = current_small
                large_derivative_outer_1 = current_large_derivative
                small_derivative_outer_1 = current_small_derivative
                current_large = large_inner_1
                current_small = small_inner_1
                diagonal_derivative_coefficient = kappa*radial_derivative_over_radius(next_inner_grid_index)
                current_large_derivative = (-diagonal_derivative_coefficient*current_large) &
                    - twice_inverse_grid_step*large_equation_coefficients(next_inner_grid_index)*current_small
                current_small_derivative = diagonal_derivative_coefficient*current_small &
                    - twice_inverse_grid_step*small_equation_coefficients(next_inner_grid_index)*current_large
            end do
        end if
        return
    end subroutine integrate_homogeneous_radial_segment
end module integrate_homogeneous_radial_segment_interface
