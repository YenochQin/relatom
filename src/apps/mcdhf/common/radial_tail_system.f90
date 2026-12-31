! Shared elimination and substitution. The paired method advances both
! columns to the first row where both two-point tail tests pass.
module radial_tail_system
    use iso_fortran_env, only: real64
    use ieee_arithmetic, only: ieee_is_finite
    use grasp_parameters, only: max_radial_points
    use radial_status, only: match_problem,radial_issue
    use radial_grid_state, only: transformed_grid_step,radial_point_count,radial_derivative_over_radius
    use radial_equation_coefficients, only: a=>large_equation_coefficients,b=>small_equation_coefficients
    use radial_dirac_workspace, only: source_p=>large_radial_source,source_q=>small_radial_source
    implicit none (type, external)
    private
    public :: eliminate, backsolve, tail_ready

    type, public :: homogeneous_tail
        real(real64) :: hp(max_radial_points),hq(max_radial_points)
    end type
    type, public :: tail_system
        real(real64) :: hk
        real(real64) :: pivot_q(max_radial_points),pivot_p(max_radial_points),coupling(max_radial_points)
        real(real64) :: rhs_q(max_radial_points),rhs_p(max_radial_points)
        real(real64) :: h_rhs_p(max_radial_points),h_rhs_q(max_radial_points)
    end type
contains
    subroutine eliminate(system,orbital_index,match,p,last,failed,issue,pair)
        use atomic_calculation_state, only: working_tolerance
        use orbital_csf_basis, only: orbital_kappa
        type(tail_system), intent(out) :: system
        integer, intent(in) :: orbital_index,match
        real(real64), intent(in) :: p(max_radial_points)
        integer, intent(out) :: last
        logical, intent(out) :: failed
        type(radial_issue), intent(inout) :: issue
        class(homogeneous_tail), optional, intent(in) :: pair
        real(real64) :: tail_tolerance,d,dnext,plus,minus,next_plus,next_minus
        real(real64) :: from_q,from_p,previous,current,small_from_p
        real(real64) :: current_h,previous_h
        logical :: pass_h,pass_s
        integer :: j

        failed = .true.
        last = 0
        if (present(pair)) issue%stage = "paired_inward"
        issue%point = match
        issue%reason = match_problem(match,radial_point_count)
        if (issue%reason/="") return
        tail_tolerance = 0.01_real64*working_tolerance
        system%hk = 0.5_real64*transformed_grid_step*real(orbital_kappa(orbital_index),real64)
        ! At match there is no preceding elimination row.
        from_p = 0
        small_from_p = 0
        current = 0
        previous = 0
        previous_h = 0
        current_h = 0
        if (present(pair)) then
            if (.not.ieee_is_finite(pair%hp(match))) then
                issue%reason = "nonfinite_h_rhs"
                return
            end if
        end if
        do j=match,radial_point_count-1
            issue%point = j
            d = system%hk*radial_derivative_over_radius(j)
            dnext = system%hk*radial_derivative_over_radius(j+1)
            plus = 1+d
            minus = 1-d
            next_plus = 1+dnext
            next_minus = 1-dnext
            issue%reason = "nonfinite_row"
            if (.not.all(ieee_is_finite([d,dnext,a(j),b(j),a(j+1),b(j+1),source_p(j),source_q(j)]))) return

            ! Previous pivots have already been checked and are never overwritten.
            if (j==match) then
                system%pivot_q(j) = plus
                system%rhs_q(j) = -source_q(j)+b(j)*p(j)
            else
                small_from_p = -b(j)/system%pivot_p(j-1)
                from_p = minus/system%pivot_p(j-1)
                if (.not.all(ieee_is_finite([small_from_p,from_p]))) return
                system%pivot_q(j) = plus-small_from_p*system%coupling(j-1)
                system%rhs_q(j) = -source_q(j)-small_from_p*system%rhs_p(j-1)
            end if
            issue%reason = "small_pivot"
            if (.not.valid_pivot(system%pivot_q(j))) return
            if (j==match) then
                from_q = -a(j)/system%pivot_q(j)
                system%rhs_p(j) = -source_p(j)-minus*p(j)-from_q*system%rhs_q(j)
            else
                from_q = (-a(j)-from_p*system%coupling(j-1))/system%pivot_q(j)
                system%rhs_p(j) = -source_p(j)-from_p*system%rhs_p(j-1)-from_q*system%rhs_q(j)
            end if
            system%pivot_p(j) = -next_plus+from_q*b(j+1)
            system%coupling(j) = next_minus*from_q-a(j+1)
            issue%reason = "large_pivot"
            if (.not.valid_pivot(system%pivot_p(j))) return
            issue%reason = "nonfinite_elimination"
            if (.not.all(ieee_is_finite([from_q,system%coupling(j),system%rhs_q(j),system%rhs_p(j)]))) return
            ! Use the same pivots and system%coupling, but zero source and a separate P(match).
            if (present(pair)) then
                issue%reason = "nonfinite_h_rhs"
                if (j==match) then
                    system%h_rhs_q(j) = b(j)*pair%hp(j)
                    system%h_rhs_p(j) = -minus*pair%hp(j)-from_q*system%h_rhs_q(j)
                else
                    system%h_rhs_q(j) = -small_from_p*system%h_rhs_p(j-1)
                    system%h_rhs_p(j) = -from_p*system%h_rhs_p(j-1)-from_q*system%h_rhs_q(j)
                end if
                if (.not.all(ieee_is_finite([system%h_rhs_p(j),system%h_rhs_q(j)]))) return
                current_h = abs(system%h_rhs_p(j)/system%pivot_p(j))
                if (.not.ieee_is_finite(current_h)) return
                issue%reason = "nonfinite_elimination"
            end if
            current = abs(system%rhs_p(j)/system%pivot_p(j))
            if (.not.ieee_is_finite(current)) return
            ! First hits are diagnostic only. A source can grow again before
            ! the other branch decays, so recheck both tests on every row.
            pass_s = tail_ready(j>match,previous,current,tail_tolerance)
            pass_h = .true.
            if (present(pair)) then
                pass_h = tail_ready(j>match,previous_h,current_h,tail_tolerance)
            end if
            if (pass_s.and.pass_h) then
                last = j
                exit
            end if
            previous = current
            previous_h = current_h
        end do
        if (last==0) then
            issue%reason = "tail_exhausted"
            return
        end if
        failed=.false.
    end subroutine

    subroutine backsolve(system,match,last,p,q,rp,rq,homogeneous,failed,issue)
        type(tail_system), intent(in) :: system
        integer, intent(in) :: match,last
        real(real64), intent(inout) :: p(:),q(:)
        real(real64), intent(in) :: rp(:),rq(:)
        logical, intent(in) :: homogeneous
        logical, intent(out) :: failed
        type(radial_issue), intent(inout) :: issue
        integer :: j

        failed = .true.
        q(last) = 0
        issue%reason = "back_substitution"
        if (homogeneous) issue%reason = "homogeneous_back_substitution"
        do j=last-1,match,-1
            issue%point = j
            if (j==last-1) then
                p(j+1) = rp(j)/system%pivot_p(j)
                q(j) = (rq(j)+b(j+1)*p(j+1))/system%pivot_q(j)
            else
                p(j+1) = (rp(j)-system%coupling(j)*q(j+1))/system%pivot_p(j)
                q(j) = (rq(j)+(1-system%hk*radial_derivative_over_radius(j+1))*q(j+1)+b(j+1)*p(j+1))/system%pivot_q(j)
            end if
            if (.not.all(ieee_is_finite([p(j+1),q(j)]))) return
        end do
        p(last+1:radial_point_count) = 0
        q(last+1:radial_point_count) = 0
        failed=.false.
    end subroutine

    pure logical function tail_ready(has_previous,previous,current,tolerance) result(ready)
        logical, intent(in) :: has_previous
        real(real64), intent(in) :: previous,current,tolerance

        ready = has_previous.and.current<=tolerance
        if (ready) ready = current+previous<=tolerance
    end function

    pure logical function valid_pivot(value)
        real(real64), intent(in) :: value
        valid_pivot = ieee_is_finite(value)
        if (valid_pivot) valid_pivot = abs(value)>0
    end function
end module radial_tail_system
