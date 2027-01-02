! Evaluate the Hartree Z functional used for transverse Breit integrals.
module evaluate_breit_hartree_z_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: evaluate_breit_hartree_z
contains

    ! Tabulate Z_k[f](r) = integral from 0 to r of (s/r)**k * f(s) ds.
    ! Read f from radial_workspace_a up to integration_last_index and return Z_k in radial_workspace_b.
    subroutine evaluate_breit_hartree_z(radius_power)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use grasp_parameters,   only: radial_workspace_capacity
        use breit_radial_powers, only: load_breit_power, apply_breit_inverse_power
        use radial_difference_coefficients, only: five_point_weights
        use radial_grid_state, only: radial_point_count, radial_grid, radial_grid_derivative
        use radial_quadrature_weights, only: endpoint_weight, odd_interior_weight, middle_weight
        use radial_quadrature_workspace, only: radial_workspace_b, integration_last_index, &
            radial_workspace_capacity, radial_workspace_a
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: radius_power

        ! Local declarations
        integer :: radial_index, first_padding_index, final_accumulated_grid_index, final_padding_index, quadrature_weight_index
        real(real64) :: radial_source(radial_workspace_capacity), radius_power_values(radial_workspace_capacity), &
            weighted_radial_source(radial_workspace_capacity)
        real(real64) :: sum, zklim
        logical :: hit, inverse_hit

        if (radius_power > 0) then
            call load_breit_power(radius_power,radius_power_values(2:radial_point_count),hit)
            if (.not.hit) radius_power_values(2:radial_point_count) = radial_grid(2:radial_point_count)**radius_power
        end if
        first_padding_index = integration_last_index + 1
        final_accumulated_grid_index = integration_last_index + 3
        final_padding_index = integration_last_index + 4
        radial_source(2:integration_last_index) = radial_grid_derivative(2:integration_last_index)* &
            radial_workspace_a(2:integration_last_index)
        weighted_radial_source(1) = 0.0_real64
        if (radius_power == 0) then
            weighted_radial_source(2:integration_last_index) = radial_source(2:integration_last_index)
        else
            weighted_radial_source(2:integration_last_index) = radius_power_values(2:integration_last_index)*radial_source &
                (2:integration_last_index)
        end if
        ! Extend the integrand by four zero samples for the outward quadrature.
        weighted_radial_source(first_padding_index:final_padding_index) = 0.0_real64
        ! Seed r**k * Z_k with the semi-open Newton-Cotes weights.
        radial_workspace_b(1) = 0.0_real64
        do radial_index = 2, 4
            sum = 0.0_real64
            do quadrature_weight_index = 2, 5
                sum = sum + five_point_weights(quadrature_weight_index,radial_index)*weighted_radial_source(quadrature_weight_index)
            end do
            radial_workspace_b(radial_index) = sum
        end do
        ! Accumulate the integral in four-point steps.
        do radial_index = 5, final_accumulated_grid_index
            radial_workspace_b(radial_index) = radial_workspace_b(radial_index-4) + endpoint_weight* &
                (weighted_radial_source(radial_index-4)+weighted_radial_source(radial_index)) + &
                odd_interior_weight*(weighted_radial_source(radial_index-3)+weighted_radial_source(radial_index-1)) + &
                    middle_weight*weighted_radial_source(radial_index-2)
        end do
        ! Use the last accumulated value beyond the support, then apply the r**(-k) factor for k>0.
        zklim = radial_workspace_b(final_accumulated_grid_index)
        if (radius_power == 0) then
            radial_workspace_b(final_padding_index:radial_point_count) = zklim
        else
            ! The accumulator has three padding points. Only physical points have radius powers.
            final_accumulated_grid_index = min(final_accumulated_grid_index,radial_point_count)
            associate(n => radial_point_count, last => final_accumulated_grid_index)
                if (hit) then
                    call apply_breit_inverse_power(radius_power,radial_workspace_b(2:n),last,zklim,inverse_hit)
                    if (inverse_hit) return
                    ! An unpaired positive column is already range checked.
                    ! Reuse the consumed source as scratch only on this partial hit.
                    radial_source(2:n) = 1.0_real64/radius_power_values(2:n)
                    radial_workspace_b(2:last) = radial_workspace_b(2:last)*radial_source(2:last)
                    if (last < n) radial_workspace_b(last+1:n) = zklim*radial_source(last+1:n)
                else
                    call normalize_uncached(radius_power_values(2:n),radial_workspace_b(2:n),last,zklim)
                end if
            end associate
        end if
        return
    end subroutine evaluate_breit_hartree_z

    ! Capacity and pretabulation lifetime must not choose the rounding rule.
    subroutine normalize_uncached(power,z,last,limit)
        use iso_fortran_env, only: real64
        use ieee_arithmetic, only: ieee_is_finite
        real(real64), intent(in) :: power(2:),limit
        real(real64), intent(inout) :: z(2:)
        integer, intent(in) :: last
        integer :: i
        real(real64) :: numerator,q

        do i = 2,ubound(power,1)
            numerator = limit
            if (i <= last) numerator = z(i)
            if (ieee_is_finite(power(i))) then
                if (power(i) >= tiny(q) .and. power(i) <= 1.0_real64/tiny(q)) then
                    q = 1.0_real64/power(i)
                    z(i) = numerator*q
                    cycle
                end if
            end if
            z(i) = numerator/power(i)
        end do
    end subroutine normalize_uncached
end module evaluate_breit_hartree_z_interface
