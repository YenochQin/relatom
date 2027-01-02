! Prepare Dirac integration coefficients on the radial grid and choose an inward/outward matching point.
module radial_dirac_coefficients
    implicit none (type, external)

    ! Module interface
    private
    public :: calculate_radial_dirac_coefficients
contains
    subroutine calculate_radial_dirac_coefficients(orbital_index, matching_grid_index, reason)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use ieee_arithmetic, only: ieee_is_finite
        use radial_status, only: match_problem
        use relativistic_parameters, only: relativity
        use atomic_calculation_state, only: working_tolerance
        use radial_grid_state, only: radial_point_count, radial_grid_derivative, radial_derivative_over_radius, &
            transformed_grid_step
        use radial_equation_coefficients, only: large_equation_coefficients, small_equation_coefficients
        use orbital_csf_basis, only: orbital_energy_parameters
        use radial_potential, only: orbital_y_potential
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: orbital_index
        integer, intent(out) :: matching_grid_index

        character(*), intent(out) :: reason

        ! Local declarations
        integer :: radial_index
        real(real64) :: negative_step_over_twice_c, binding_energy, twice_c_squared_minus_energy, grid_derivative, &
            & scaled_orbital_potential
        logical :: searching_for_match
        matching_grid_index = 0
        reason = match_problem(0,radial_point_count)
        if (reason=="invalid_grid") return
        searching_for_match = .true.
        ! Store step-scaled off-diagonal coefficients for integration in the transformed coordinate.
        negative_step_over_twice_c = -transformed_grid_step/relativity%twice_speed_of_light()
        binding_energy = orbital_energy_parameters(orbital_index)
        twice_c_squared_minus_energy = relativity%twice_speed_of_light_squared() - binding_energy
        large_equation_coefficients(1) = 0.0_real64
        small_equation_coefficients(1) = 0.0_real64
        do radial_index = 2, radial_point_count
            grid_derivative = radial_grid_derivative(radial_index)
            scaled_orbital_potential = orbital_y_potential(radial_index)*radial_derivative_over_radius(radial_index)
            large_equation_coefficients(radial_index) = &
                & negative_step_over_twice_c*(twice_c_squared_minus_energy*grid_derivative + scaled_orbital_potential)
            small_equation_coefficients(radial_index) = negative_step_over_twice_c*(binding_energy*grid_derivative - &
                & scaled_orbital_potential)
            if (.not.ieee_is_finite(large_equation_coefficients(radial_index)).or. &
                .not.ieee_is_finite(small_equation_coefficients(radial_index))) then
                matching_grid_index = radial_index
                reason = "nonfinite_coefficient"
                return
            end if
            ! Use the first small-equation coefficient with the opposite sign to the origin value.
            if (.not.searching_for_match) cycle
            if (abs(sign(1.0_real64,small_equation_coefficients(radial_index))+sign(1.0_real64, &
                & small_equation_coefficients(1))) >= working_tolerance) cycle
            matching_grid_index = radial_index
            searching_for_match = .false.
        end do
        reason = match_problem(matching_grid_index,radial_point_count)
    end subroutine calculate_radial_dirac_coefficients
end module radial_dirac_coefficients
