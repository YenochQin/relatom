! Identify stored radii with a production default grid. The RAD--WFN stream keeps the radii
! but not the grid parameters, so a candidate is accepted only when the rebuilt grid matches
! every stored radius bit for bit.
module radial_grid_identification
    use, intrinsic :: iso_fortran_env, only: int64, real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none (type, external)

    private
    public :: radial_grid_match, identify_default_radial_grid

    type :: radial_grid_match
        logical :: verified = .false.
        character(:), allocatable :: family, reason
        real(real64) :: nuclear_charge = 0.0_real64, radial_grid_scale = 0.0_real64, transformed_grid_step = 0.0_real64, &
            asymptotic_grid_step = 0.0_real64
        integer :: radial_point_count = 0
    end type
contains
    ! The caller supplies finite, strictly increasing radii that start at zero. A verified match
    ! leaves the production grid, its Jacobian and the quadrature weights describing these radii.
    subroutine identify_default_radial_grid(radii, match)
        use grasp_parameters, only: max_radial_points
        real(real64), intent(in) :: radii(:)
        type(radial_grid_match), intent(out) :: match

        match%family = "none"
        match%reason = ""
        if (size(radii) < 2) then
            match%reason = "fewer than two stored radii"
            return
        end if
        if (size(radii) > max_radial_points) then
            match%reason = "stored radii exceed the production grid capacity"
            return
        end if
        ! Keep the production expressions so constant folding gives the same scale.
        if (matches_default_grid(radii, "default_finite_nucleus", 2.0e-6_real64, 5.0e-2_real64, max_radial_points, &
            match)) return
        if (matches_default_grid(radii, "default_point_nucleus", exp((-65.0_real64/16.0_real64)), 0.5_real64**4, &
            min(220,max_radial_points), match)) return
        match%reason = "stored radii differ from the default finite- and point-nucleus grids"
    end subroutine identify_default_radial_grid

    ! Infer an integral nuclear charge from r(2), rebuild the default grid and compare bits.
    logical function matches_default_grid(radii, family, charge_scale, grid_step, point_count, match) result(found)
        use debug_output_settings, only: rmcdhf_debug_flags
        use radial_grid_setup, only: initialize_radial_grid
        use radial_grid_state, only: radial_grid, radial_point_count, radial_grid_scale, transformed_grid_step, &
            asymptotic_grid_step
        use radial_stencil_weights, only: initialize_radial_stencil_weights
        real(real64), intent(in) :: radii(:)
        character(*), intent(in) :: family
        real(real64), intent(in) :: charge_scale, grid_step
        integer, intent(in) :: point_count
        type(radial_grid_match), intent(inout) :: match
        real(real64) :: charge_estimate, nuclear_charge
        integer :: stored_count

        found = .false.
        stored_count = size(radii)
        if (stored_count > point_count) return
        charge_estimate = charge_scale*(exp(grid_step) - 1.0_real64)/radii(2)
        if (.not. ieee_is_finite(charge_estimate)) return
        if (charge_estimate < 0.5_real64 .or. charge_estimate > 1.0e3_real64) return
        nuclear_charge = real(nint(charge_estimate), real64)
        if (abs(charge_estimate - nuclear_charge) > 1.0e-6_real64*nuclear_charge) return
        rmcdhf_debug_flags = .false.
        radial_grid_scale = charge_scale/nuclear_charge
        transformed_grid_step = grid_step
        asymptotic_grid_step = 0.0_real64
        radial_point_count = point_count
        call initialize_radial_stencil_weights
        call initialize_radial_grid
        if (any(transfer(radial_grid(:stored_count), 0_int64, stored_count) /= transfer(radii, 0_int64, stored_count))) &
            return
        found = .true.
        match%verified = .true.
        match%family = family
        match%nuclear_charge = nuclear_charge
        match%radial_grid_scale = radial_grid_scale
        match%transformed_grid_step = transformed_grid_step
        match%asymptotic_grid_step = asymptotic_grid_step
        match%radial_point_count = radial_point_count
    end function matches_default_grid
end module radial_grid_identification
