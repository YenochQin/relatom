! Interleaved R_k = r**k and Q_k = 1/R_k for missing Breit pretabulations.
module breit_radial_powers
    use, intrinsic :: iso_fortran_env, only: int64, real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use radial_grid_factors, only: prepare_radial_grid_factors, factor_usage, copy_factor_column, multiply_by_column, &
        common_minimum
    use radial_grid_state, only: radial_grid, radial_point_count
    use orbital_csf_basis, only: orbital_count, orbital_two_j
    use satisfies_breit_group1_triangle_interface, only: satisfies_breit_group1_triangle
    use satisfies_breit_group2_triangle_interface, only: satisfies_breit_group2_triangle
    implicit none (type, external)
    private
    public :: prepare_breit_powers, load_breit_power, highest_breit_power, apply_breit_inverse_power

    ! A later publication by another stage must never be interpreted as powers.
    integer(int64) :: power_publication = 0
contains
    integer function highest_breit_power(missing) result(highest)
        logical, intent(in) :: missing(2)
        integer :: a, b, k, top

        highest = 0
        if (.not.any(missing)) return
        top = maxval(orbital_two_j(:orbital_count))
        ! Any admissible pair can be paired with itself. Group 1 uses k directly,
        ! group 2 uses k-1 and k+1, including the zero-frequency branch.
        do k = top+1, 1, -1
            do a = 1, orbital_count
                do b = 1, a
                    if (missing(1)) then
                        if (satisfies_breit_group1_triangle(a,b,a,b,k)) highest = k
                    end if
                    if (missing(2) .and. k > 1) then
                        if (satisfies_breit_group2_triangle(a,b,a,b,k-1)) highest = k
                    end if
                    if (highest /= 0) return
                end do
            end do
        end do
    end function

    ! Bound each normal power before evaluating it. For x in [2**(e-1),2**e)
    ! these conservative bounds also protect intermediate positive integer powers.
    integer function safe_prefix(demand) result(count)
        integer, intent(in) :: demand
        integer :: i, e

        count = demand
        do i = 2, radial_point_count
            if (count == 0) return
            if (.not.ieee_is_finite(radial_grid(i))) then
                count = 0
                return
            end if
            if (radial_grid(i) <= 0.0_real64) then
                count = 0
                return
            end if
            e = exponent(radial_grid(i))
            ! Keep the reciprocal normal too, even for the largest radius.
            if (e > 0) count = min(count,(maxexponent(1.0_real64)-3)/e)
            if (e < 1) count = min(count,(1-minexponent(1.0_real64))/(1-e))
        end do
    end function

    subroutine build_powers(r,dr,dr_over_r,step,columns,success)
        real(real64), intent(in) :: r(2:), dr(2:), dr_over_r(2:), step
        real(real64), intent(out) :: columns(2:,:)
        logical, intent(out) :: success
        integer :: column

        do column = 1, size(columns,2), 2
            ! Core Hartree Y/Z forms its next power by multiplication. Breit does not.
            columns(:,column) = r**((column+1)/2)
            ! A partial allocation may end with just the positive power.
            if (column < size(columns,2)) columns(:,column+1) = 1.0_real64/columns(:,column)
        end do
        success = .true.
    end subroutine

    subroutine prepare_breit_powers(enabled,installed,limit,agree)
        logical, intent(in) :: enabled, installed(2)
        integer(int64), intent(in) :: limit
        procedure(common_minimum), optional :: agree
        integer :: demand

        power_publication = 0
        demand = 0
        if (enabled .and. limit > 0) demand = safe_prefix(highest_breit_power(.not.installed))
        call prepare_radial_grid_factors(2*demand,limit,storage_size(power_publication,kind=int64)/8,build_powers,agree)
        if (factor_usage%columns > 0) power_publication = factor_usage%publications
    end subroutine

    subroutine load_breit_power(k,values,hit)
        integer, intent(in) :: k
        real(real64), intent(inout) :: values(2:)
        logical, intent(out) :: hit

        hit = .false.
        if (power_publication == 0 .or. power_publication /= factor_usage%publications) return
        if (k < 1 .or. k > (factor_usage%columns+1)/2) return
        call copy_factor_column(2*k-1,values,hit)
    end subroutine

    subroutine apply_breit_inverse_power(k,values,last,tail,hit)
        integer, intent(in) :: k,last
        real(real64), intent(inout) :: values(2:)
        real(real64), intent(in) :: tail
        logical, intent(out) :: hit

        hit = .false.
        if (power_publication == 0 .or. power_publication /= factor_usage%publications) return
        if (k < 1 .or. k > factor_usage%columns/2) return
        call multiply_by_column(2*k,values,last,tail,hit)
    end subroutine apply_breit_inverse_power
end module breit_radial_powers
