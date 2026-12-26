! Build the inhomogeneous source for the coupled radial Dirac equations.
module build_radial_inhomogeneous_terms_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: build_radial_inhomogeneous_terms, solve_inhomogeneous_origin
contains

    ! Both the orbital update and the saved-state check use the same active sources.
    subroutine solve_inhomogeneous_origin(index, slope, p, small_origin, q, failed)
        use iso_fortran_env, only: real64
        use grasp_parameters, only: max_radial_points
        use radial_origin_solution, only: solve_radial_origin
        use scf_iteration_state, only: direct_coefficient_count, direct_orbital_indices, direct_coefficients
        use scf_radial_potentials, only: large_exchange_source, small_exchange_source
        integer, intent(in) :: index
        real(real64), intent(in) :: slope
        real(real64), intent(inout) :: p(max_radial_points), q(max_radial_points)
        real(real64), intent(out) :: small_origin
        logical, intent(out) :: failed

        call solve_radial_origin(index, 2, slope, p, small_origin, q, failed, &
            direct_coefficient_count=direct_coefficient_count, direct_orbital_indices=direct_orbital_indices, &
            direct_coefficients=direct_coefficients, large_exchange_source=large_exchange_source, &
            small_exchange_source=small_exchange_source)
    end subroutine solve_inhomogeneous_origin

    ! Prepare the exchange and deferred-correction sources consumed by the inward and outward integrators.
    subroutine build_radial_inhomogeneous_terms(orbital_index)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use radial_dirac_workspace, only: large_deferred_correction, small_deferred_correction
        use radial_grid_state, only: radial_point_count, radial_derivative_over_radius, transformed_grid_step
        use radial_dirac_workspace, only: large_radial_source, small_radial_source
        use scf_radial_potentials, only: large_exchange_source, small_exchange_source
        implicit none (type, external)

        ! Arguments
        integer  :: orbital_index

        ! Local declarations
        integer :: penultimate_radial_index
        real(real64) :: negative_half_grid_step
        negative_half_grid_step = -transformed_grid_step*0.5_real64
        ! Set the origin entries to zero and combine adjacent exchange samples for each grid step.
        penultimate_radial_index = radial_point_count - 1
        large_radial_source(1) = 0.0_real64
        small_radial_source(1) = 0.0_real64
        large_radial_source(2:penultimate_radial_index) = &
            negative_half_grid_step*(large_exchange_source(3:penultimate_radial_index+1)*radial_derivative_over_radius &
            (3:penultimate_radial_index+1)+ &
            large_exchange_source(2:penultimate_radial_index)*radial_derivative_over_radius(2:penultimate_radial_index)) + &
                large_deferred_correction(2&
            :penultimate_radial_index)
        small_radial_source(2:penultimate_radial_index) = &
            negative_half_grid_step*(small_exchange_source(3:penultimate_radial_index+1)*radial_derivative_over_radius &
            (3:penultimate_radial_index+1)+ &
            small_exchange_source(2:penultimate_radial_index)*radial_derivative_over_radius(2:penultimate_radial_index)) + &
                small_deferred_correction(2&
            :penultimate_radial_index)
        large_radial_source(radial_point_count) = &
            negative_half_grid_step*large_exchange_source(radial_point_count)*radial_derivative_over_radius(radial_point_count) + &
            & large_deferred_correction(radial_point_count)
        small_radial_source(radial_point_count) = &
            negative_half_grid_step*large_exchange_source(radial_point_count)*radial_derivative_over_radius(radial_point_count) + &
            & small_deferred_correction(radial_point_count)
        return
    end subroutine build_radial_inhomogeneous_terms
end module build_radial_inhomogeneous_terms_interface
