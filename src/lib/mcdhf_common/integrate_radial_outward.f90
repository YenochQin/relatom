! Integrate the coupled radial Dirac equations from the origin to the matching point.
module integrate_radial_outward_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: integrate_radial_outward
contains

    ! The large and small components must already be tabulated at the first three points.
    ! Propagate both components to matching_grid_index to join the inward solution.
    subroutine integrate_radial_outward(orbital_index, matching_grid_index, large_component_values, small_component_values)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use grasp_parameters,    only: max_radial_points
        use radial_grid_state,           only: transformed_grid_step, radial_derivative_over_radius
        use radial_dirac_workspace,            only: large_equation_coefficients, small_equation_coefficients, &
            large_radial_source, small_radial_source
        use orbital_csf_basis, only: orbital_kappa
        implicit none (type, external)

        ! Arguments
        integer , intent(in) :: orbital_index
        integer , intent(in) :: matching_grid_index
        real(real64) , intent(inout) :: large_component_values(max_radial_points)
        real(real64) , intent(inout) :: small_component_values(max_radial_points)

        ! Local declarations
        integer :: radial_index
        real(real64) :: dkhb2, dkhb2f, cpi, cmi, current_large_component, current_small_component, &
            current_large_equation_coefficient, current_small_equation_coefficient, cpim1, cmim1, &
            previous_large_component, previous_small_component, previous_large_equation_coefficient, &
                previous_small_equation_coefficient, ucim1, udim1, uei
        ! One global initialization
        dkhb2 = 0.5_real64*transformed_grid_step*real(orbital_kappa(orbital_index), kind=real64)
        ! Start the recurrence from the third sample supplied by the origin solver.
        radial_index = 3
        dkhb2f = dkhb2*radial_derivative_over_radius(radial_index)
        cpi = 1.0_real64 + dkhb2f
        cmi = 1.0_real64 - dkhb2f
        current_large_component = large_component_values(radial_index)
        current_small_component = small_component_values(radial_index)
        current_large_equation_coefficient = large_equation_coefficients(radial_index)
        current_small_equation_coefficient = small_equation_coefficients(radial_index)
        ! Propagate from the fourth sample through the matching point.
        do radial_index = 4, matching_grid_index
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
            current_large_component = (cmi*ucim1 - current_large_equation_coefficient*udim1)/uei
            current_small_component = (cpi*udim1 - current_small_equation_coefficient*ucim1)/uei
            large_component_values(radial_index) = current_large_component
            small_component_values(radial_index) = current_small_component
        end do
        return
    end subroutine integrate_radial_outward
end module integrate_radial_outward_interface
