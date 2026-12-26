! Integrate the coupled radial Dirac equations from the origin to the matching point.
module integrate_radial_outward_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: integrate_radial_outward
contains

    ! The large and small components must already be tabulated at the first six points.
    ! Propagate both components to matching_grid_index to join the inward solution.
    subroutine integrate_radial_outward(orbital_index, matching_grid_index, large_component_values, small_component_values, &
        failed, failure_point)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
        use grasp_parameters,    only: max_radial_points
        use radial_grid_state,           only: transformed_grid_step, radial_derivative_over_radius, radial_point_count
        use radial_equation_coefficients, only: large_equation_coefficients, small_equation_coefficients
        use radial_dirac_workspace, only: large_radial_source, small_radial_source
        use orbital_csf_basis, only: orbital_kappa
        use radial_difference_coefficients, only: scf_origin_last
        use radial_status, only: match_problem, positive_finite
        implicit none (type, external)

        ! Arguments
        integer , intent(in) :: orbital_index
        integer , intent(in) :: matching_grid_index
        real(real64) , intent(inout) :: large_component_values(max_radial_points)
        real(real64) , intent(inout) :: small_component_values(max_radial_points)

        logical, intent(out) :: failed
        integer, optional, intent(out) :: failure_point

        ! Local declarations
        integer :: radial_index
        real(real64) :: dkhb2, dkhb2f, cpi, cmi, current_large_component, current_small_component, &
            current_large_equation_coefficient, current_small_equation_coefficient, cpim1, cmim1, &
            previous_large_component, previous_small_component, previous_large_equation_coefficient, &
                previous_small_equation_coefficient, ucim1, udim1, uei
        failed = .true.
        if (present(failure_point)) failure_point = matching_grid_index
        if (match_problem(matching_grid_index,radial_point_count)/="") return
        ! One global initialization
        dkhb2 = 0.5_real64*transformed_grid_step*real(orbital_kappa(orbital_index), kind=real64)
        ! Start the recurrence from the last sample supplied by the origin solver.
        radial_index = scf_origin_last
        dkhb2f = dkhb2*radial_derivative_over_radius(radial_index)
        cpi = 1.0_real64 + dkhb2f
        cmi = 1.0_real64 - dkhb2f
        current_large_component = large_component_values(radial_index)
        current_small_component = small_component_values(radial_index)
        current_large_equation_coefficient = large_equation_coefficients(radial_index)
        current_small_equation_coefficient = small_equation_coefficients(radial_index)
        ! Propagate from the seventh sample through the matching point.
        do radial_index = scf_origin_last+1, matching_grid_index
            if (present(failure_point)) failure_point = radial_index
            cpim1 = cpi
            cmim1 = cmi
            dkhb2f = dkhb2*radial_derivative_over_radius(radial_index)
            cpi = 1.0_real64 + dkhb2f
            cmi = 1.0_real64 - dkhb2f
            previous_large_component = current_large_component
            previous_small_component = current_small_component
            previous_large_equation_coefficient = current_large_equation_coefficient
            previous_small_equation_coefficient = current_small_equation_coefficient
            current_large_equation_coefficient = large_equation_coefficients(radial_index)
            current_small_equation_coefficient = small_equation_coefficients(radial_index)
            ucim1 = cmim1*previous_large_component - previous_large_equation_coefficient*previous_small_component + &
                large_radial_source(radial_index-1)
            udim1 = cpim1*previous_small_component - previous_small_equation_coefficient*previous_large_component + &
                small_radial_source(radial_index-1)
            uei = cpi*cmi - current_large_equation_coefficient*current_small_equation_coefficient
            if (.not.positive_finite(abs(uei),tiny(uei))) return
            current_large_component = (cmi*ucim1 - current_large_equation_coefficient*udim1)/uei
            current_small_component = (cpi*udim1 - current_small_equation_coefficient*ucim1)/uei
            if (.not.ieee_is_finite(current_large_component) .or. .not.ieee_is_finite(current_small_component)) return
            large_component_values(radial_index) = current_large_component
            small_component_values(radial_index) = current_small_component
        end do
        if (present(failure_point)) failure_point = 0
        failed = .false.
    end subroutine integrate_radial_outward
end module integrate_radial_outward_interface
