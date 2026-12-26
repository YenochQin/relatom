! Crout elimination for the five-band tail system. P(match) and Q(last) are fixed.
module integrate_radial_inward_interface
    use iso_fortran_env, only: real64, output_unit
    use ieee_arithmetic, only: ieee_is_finite
    use grasp_parameters, only: max_radial_points
    use radial_status, only: match_problem, radial_issue
    implicit none (type, external)
    private
    public :: integrate_radial_inward
contains
    subroutine integrate_radial_inward(orbital_index,match,p,q,last,failed,issue,recording)
        use atomic_calculation_state, only: working_tolerance
        use radial_grid_state, only: transformed_grid_step, radial_point_count, radial_derivative_over_radius
        use radial_equation_coefficients, only: a=>large_equation_coefficients, b=>small_equation_coefficients
        use radial_dirac_workspace, only: source_p=>large_radial_source, source_q=>small_radial_source
        use orbital_csf_basis, only: orbital_kappa
        integer, intent(in) :: orbital_index,match
        real(real64), intent(inout) :: p(max_radial_points),q(max_radial_points)
        integer, intent(out) :: last
        logical, intent(out) :: failed
        type(radial_issue), intent(inout) :: issue
        logical, intent(in) :: recording

        real(real64) :: pivot_q(max_radial_points),pivot_p(max_radial_points),coupling(max_radial_points)
        real(real64) :: rhs_q(max_radial_points),rhs_p(max_radial_points)
        real(real64) :: tail_tolerance,hk,d,dnext,plus,minus,next_plus,next_minus
        real(real64) :: from_q,from_p,previous,current,small_from_p
        real(real64) :: row_scale,min_pivot,growth,residual,terms(5)
        integer :: j,weakest

        failed = .true.
        last = 0
        issue%point = match
        issue%reason = match_problem(match,radial_point_count)
        if (issue%reason/="") return
        tail_tolerance = 0.01_real64*working_tolerance
        hk = 0.5_real64*transformed_grid_step*real(orbital_kappa(orbital_index),real64)
        previous = 0
        min_pivot = huge(min_pivot)
        weakest = match
        growth = 0
        do j=match,radial_point_count-1
            issue%point = j
            d = hk*radial_derivative_over_radius(j)
            dnext = hk*radial_derivative_over_radius(j+1)
            plus = 1+d
            minus = 1-d
            next_plus = 1+dnext
            next_minus = 1-dnext
            issue%reason = "nonfinite_row"
            if (.not.all(ieee_is_finite([d,dnext,a(j),b(j),a(j+1),b(j+1),source_p(j),source_q(j)]))) return

            ! Previous pivots have already been checked and are never overwritten.
            if (j==match) then
                pivot_q(j) = plus
                rhs_q(j) = -source_q(j)+b(j)*p(j)
            else
                small_from_p = -b(j)/pivot_p(j-1)
                from_p = minus/pivot_p(j-1)
                if (.not.all(ieee_is_finite([small_from_p,from_p]))) return
                pivot_q(j) = plus-small_from_p*coupling(j-1)
                rhs_q(j) = -source_q(j)-small_from_p*rhs_p(j-1)
            end if
            issue%reason = "small_pivot"
            if (.not.valid_pivot(pivot_q(j))) return
            if (j==match) then
                from_q = -a(j)/pivot_q(j)
                rhs_p(j) = -source_p(j)-minus*p(j)-from_q*rhs_q(j)
            else
                from_q = (-a(j)-from_p*coupling(j-1))/pivot_q(j)
                rhs_p(j) = -source_p(j)-from_p*rhs_p(j-1)-from_q*rhs_q(j)
            end if
            pivot_p(j) = -next_plus+from_q*b(j+1)
            coupling(j) = next_minus*from_q-a(j+1)
            issue%reason = "large_pivot"
            if (.not.valid_pivot(pivot_p(j))) return
            issue%reason = "nonfinite_elimination"
            if (.not.all(ieee_is_finite([from_q,coupling(j),rhs_q(j),rhs_p(j)]))) return
            if (recording) then
                row_scale = max(abs(plus),abs(next_minus),abs(b(j)),abs(b(j+1)))
                call track_pivot(pivot_q(j),row_scale,abs(pivot_q(j)))
                row_scale = max(abs(minus),abs(next_plus),abs(a(j)),abs(a(j+1)))
                call track_pivot(pivot_p(j),row_scale,max(abs(pivot_p(j)),abs(coupling(j))))
            end if
            current = abs(rhs_p(j)/pivot_p(j))
            if (.not.ieee_is_finite(current)) return
            if (j>match.and.current<=tail_tolerance) then
                if (current+previous<=tail_tolerance) then
                    last = j
                    exit
                end if
            end if
            previous = current
        end do
        if (last==0) then
            issue%reason = "tail_exhausted"
            return
        end if

        q(last) = 0
        issue%reason = "back_substitution"
        residual = 0
        do j=last-1,match,-1
            issue%point = j
            if (j==last-1) then
                p(j+1) = rhs_p(j)/pivot_p(j)
                q(j) = (rhs_q(j)+b(j+1)*p(j+1))/pivot_q(j)
            else
                p(j+1) = (rhs_p(j)-coupling(j)*q(j+1))/pivot_p(j)
                q(j) = (rhs_q(j)+(1-hk*radial_derivative_over_radius(j+1))*q(j+1)+b(j+1)*p(j+1))/pivot_q(j)
            end if
            if (.not.all(ieee_is_finite([p(j+1),q(j)]))) return
        end do
        p(last+1:radial_point_count) = 0
        q(last+1:radial_point_count) = 0
        if (recording) then
            do j=match,last-1
                d = hk*radial_derivative_over_radius(j)
                dnext = hk*radial_derivative_over_radius(j+1)
                terms = [(1+dnext)*p(j+1),a(j+1)*q(j+1),-(1-d)*p(j),a(j)*q(j),-source_p(j)]
                residual = max(residual,relative_residual(terms))
                terms = [(1-dnext)*q(j+1),b(j+1)*p(j+1),-(1+d)*q(j),b(j)*p(j),-source_q(j)]
                residual = max(residual,relative_residual(terms))
            end do
            write(output_unit,'(2a,3(a,i0),4(a,es16.8e3))') "SCF inward stage=",trim(issue%stage), &
                " index=",orbital_index," weakest=",weakest," last=",last," pivot_ratio=",min_pivot, &
                " growth=",growth," residual=",residual," tail=",current+previous
        end if
        issue = radial_issue()
        failed = .false.
    contains
        subroutine track_pivot(pivot,row,peak)
            real(real64), intent(in) :: pivot,row,peak
            real(real64) :: ratio
            ratio = abs(pivot)/max(tiny(row),row)
            if (ratio<min_pivot) then
                min_pivot = ratio
                weakest = j
            end if
            growth = max(growth,peak/max(tiny(row),row))
        end subroutine
    end subroutine

    pure logical function valid_pivot(value)
        real(real64), intent(in) :: value
        valid_pivot = ieee_is_finite(value)
        if (valid_pivot) valid_pivot = abs(value)>0
    end function

    pure real(real64) function relative_residual(terms) result(value)
        real(real64), intent(in) :: terms(:)
        real(real64) :: scaled(size(terms))
        scaled = terms/max(tiny(value),maxval(abs(terms)))
        value = abs(sum(scaled))/max(tiny(value),sum(abs(scaled)))
    end function
end module integrate_radial_inward_interface
