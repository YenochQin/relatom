! Integrate a radial integrand using an origin power-law fit and composite five-point quadrature.
module radial_quadrature
    implicit none (type, external)

    ! Module interface
    private
    public :: integrate_radial_grid, integrate_radial_grid_terms
contains
    subroutine integrate_radial_grid(integral)
        use iso_fortran_env, only: real64
        real(real64), intent(out) :: integral
        call integrate_radial_grid_terms(integral)
    end subroutine integrate_radial_grid

    ! Optional attribution to grid samples. Keep the scalar reduction and
    ! the origin fit independent of how a diagnostic partitions the grid.
    subroutine integrate_radial_grid_terms(integral, terms)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use radial_grid_state, only: radial_grid, radial_grid_derivative
        use radial_quadrature_weights, only: endpoint_weight, odd_interior_weight, middle_weight, shared_endpoint_weight
        use radial_quadrature_workspace, only: radial_workspace_a, integration_last_index
        implicit none (type, external)

        ! Arguments
        real(real64), intent(out) :: integral
        real(real64), optional, intent(out) :: terms(:)

        ! Local declarations
        integer :: penultimate_grid_index, radial_index, next_radial_index
        real(real64) :: weighted_value, next_weighted_value, next_integrand, integrand, &
            & integrand_ratio, next_radius, radius, origin_power
        ! Workspace A contains f(r) times dr/dt. Find a usable pair for the small-radius power fit.
        if (present(terms)) then
            if (size(terms) /= integration_last_index) error stop "Radial contribution length mismatch"
            terms = 0.0_real64
        end if
        penultimate_grid_index = integration_last_index - 1
        do radial_index = 2, penultimate_grid_index
            weighted_value = radial_workspace_a(radial_index)
            if (abs(weighted_value) <= 0.0_real64) cycle
            next_radial_index = radial_index + 1
            next_weighted_value = radial_workspace_a(next_radial_index)
            if (abs(next_weighted_value) <= 0.0_real64) cycle
            if ((weighted_value < 0.0_real64) .neqv. (next_weighted_value < 0.0_real64)) cycle
            next_integrand = next_weighted_value/radial_grid_derivative(next_radial_index)
            integrand = weighted_value/radial_grid_derivative(radial_index)
            next_radius = radial_grid(next_radial_index)
            radius = radial_grid(radial_index)
            ! Keep the original arithmetic for ordinary, integrable powers.
            ! A very large ratio need not be formed to compute its logarithm.
            if (abs(next_integrand) <= 0.0_real64 .or. abs(integrand) <= 0.0_real64) then
                origin_power = -1.0_real64
            else if (abs(exponent(next_integrand)-exponent(integrand)) >= maxexponent(radius)-1) then
                origin_power = (log(abs(next_integrand))-log(abs(integrand)))/log(next_radius/radius)
            else
                integrand_ratio = next_integrand/integrand
                origin_power = log(integrand_ratio)/log(next_radius/radius)
            end if
            if (origin_power > -1.0_real64) then
                integral = (radius*integrand)/(origin_power + 1.0_real64)
                ! The fitted prefix belongs to its first usable sample.
                if (present(terms)) terms(radial_index) = integral
            else
                integral = bounded_origin(radial_index,terms)
            end if
            ! Pad the tail in the shared workspace for the last five-point panel.
            radial_workspace_a(integration_last_index+1:3+integration_last_index) = 0.0_real64
            integral = integral + endpoint_weight*weighted_value
            integral = integral + sum(odd_interior_weight*(radial_workspace_a(next_radial_index:integration_last_index:4) + &
                radial_workspace_a(next_radial_index+2:integration_last_index+2:4)) + &
                middle_weight*radial_workspace_a(next_radial_index+1:integration_last_index+1:4) + &
                shared_endpoint_weight*radial_workspace_a(next_radial_index+3:integration_last_index+3:4))
            ! A final point on a panel boundary received the weight of a shared endpoint.
            if (mod(integration_last_index - radial_index, 4) == 0) &
                integral = integral - endpoint_weight*radial_workspace_a(integration_last_index)
            if (present(terms)) then
                associate(i=>radial_index,n=>integration_last_index,a=>radial_workspace_a)
                    terms(i) = terms(i) + endpoint_weight*weighted_value
                    terms(i+1:n:4) = odd_interior_weight*a(i+1:n:4)
                    terms(i+2:n:4) = middle_weight*a(i+2:n:4)
                    terms(i+3:n:4) = odd_interior_weight*a(i+3:n:4)
                    terms(i+4:n:4) = shared_endpoint_weight*a(i+4:n:4)
                    if (mod(n-i,4)==0) terms(n) = terms(n) - endpoint_weight*a(n)
                end associate
            end if
            return
        end do
        integral = bounded_origin(integration_last_index,terms)
    end subroutine integrate_radial_grid_terms

    ! If no integrable power is available, integrate the sampled prefix in r
    ! by linear interpolation from a regular zero at the origin. Sample 1 of
    ! the workspace is not always set by callers and must not be read.
    real(real64) function bounded_origin(last,terms) result(area)
        use, intrinsic :: iso_fortran_env, only: real64
        use radial_grid_state, only: radial_grid, radial_grid_derivative
        use radial_quadrature_workspace, only: radial_workspace_a
        integer, intent(in) :: last
        real(real64), optional, intent(inout) :: terms(:)
        integer :: i
        real(real64) :: value, previous

        area = 0.0_real64
        previous = 0.0_real64
        do i = 2,last
            value = radial_workspace_a(i)/radial_grid_derivative(i)
            area = area + (radial_grid(i)-radial_grid(i-1))*(0.5_real64*previous + 0.5_real64*value)
            if (present(terms)) then
                terms(i-1) = terms(i-1) + (radial_grid(i)-radial_grid(i-1))*(0.5_real64*previous)
                terms(i) = (radial_grid(i)-radial_grid(i-1))*(0.5_real64*value)
            end if
            previous = value
        end do
    end function bounded_origin
end module radial_quadrature
