! Crout elimination for the five-band tail system. P(match) and Q(last) are fixed.
module integrate_radial_inward_interface
    use iso_fortran_env, only: real64, output_unit
    use ieee_arithmetic, only: ieee_is_finite
    use grasp_parameters, only: max_radial_points
    use radial_status, only: match_problem, radial_issue
    implicit none (type, external)
    private
    public :: integrate_radial_inward, report_combination

    ! Optional second column for Method 3. The caller supplies the homogeneous
    ! outward solution through match; both columns leave with the same Q(last)=0.
    type, public :: paired_tail
        real(real64) :: hp(max_radial_points), hq(max_radial_points)
        integer :: first_h, first_s
        real(real64) :: uh(2), us(2)
    end type
contains
    subroutine integrate_radial_inward(orbital_index,match,p,q,last,failed,issue,recording,pair)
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
        type(paired_tail), optional, intent(inout) :: pair

        real(real64) :: pivot_q(max_radial_points),pivot_p(max_radial_points),coupling(max_radial_points)
        real(real64) :: rhs_q(max_radial_points),rhs_p(max_radial_points)
        real(real64) :: h_rhs_p(max_radial_points),h_rhs_q(max_radial_points)
        real(real64) :: tail_tolerance,hk,d,dnext,plus,minus,next_plus,next_minus
        real(real64) :: from_q,from_p,previous,current,small_from_p
        real(real64) :: row_scale,min_pivot,growth
        real(real64) :: current_h,previous_h
        logical :: pass_h,pass_s
        integer :: j,weakest

        failed = .true.
        last = 0
        if (present(pair)) issue%stage = "paired_inward"
        issue%point = match
        issue%reason = match_problem(match,radial_point_count)
        if (issue%reason/="") return
        tail_tolerance = 0.01_real64*working_tolerance
        hk = 0.5_real64*transformed_grid_step*real(orbital_kappa(orbital_index),real64)
        ! At match there is no preceding elimination row.
        from_p = 0
        small_from_p = 0
        current = 0
        previous = 0
        previous_h = 0
        current_h = 0
        if (present(pair)) then
            pair%first_h = 0
            pair%first_s = 0
            if (.not.ieee_is_finite(pair%hp(match))) then
                issue%reason = "nonfinite_h_rhs"
                return
            end if
        end if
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
            ! Use the same pivots and coupling, but zero source and a separate P(match).
            if (present(pair)) then
                issue%reason = "nonfinite_h_rhs"
                if (j==match) then
                    h_rhs_q(j) = b(j)*pair%hp(j)
                    h_rhs_p(j) = -minus*pair%hp(j)-from_q*h_rhs_q(j)
                else
                    h_rhs_q(j) = -small_from_p*h_rhs_p(j-1)
                    h_rhs_p(j) = -from_p*h_rhs_p(j-1)-from_q*h_rhs_q(j)
                end if
                if (.not.all(ieee_is_finite([h_rhs_p(j),h_rhs_q(j)]))) return
                current_h = abs(h_rhs_p(j)/pivot_p(j))
                if (.not.ieee_is_finite(current_h)) return
                issue%reason = "nonfinite_elimination"
            end if
            if (recording) then
                row_scale = max(abs(plus),abs(next_minus),abs(b(j)),abs(b(j+1)))
                call track_pivot(pivot_q(j),row_scale,abs(pivot_q(j)))
                row_scale = max(abs(minus),abs(next_plus),abs(a(j)),abs(a(j+1)))
                call track_pivot(pivot_p(j),row_scale,max(abs(pivot_p(j)),abs(coupling(j))))
            end if
            current = abs(rhs_p(j)/pivot_p(j))
            if (.not.ieee_is_finite(current)) return
            ! First hits are diagnostic only. A source can grow again before
            ! the other branch decays, so recheck both tests on every row.
            pass_s = tail_ready(j>match,previous,current,tail_tolerance)
            pass_h = .true.
            if (present(pair)) then
                pass_h = tail_ready(j>match,previous_h,current_h,tail_tolerance)
                if (pass_h.and.pair%first_h==0) pair%first_h = j
                if (pass_s.and.pair%first_s==0) pair%first_s = j
            end if
            if (pass_s.and.pass_h) then
                last = j
                exit
            end if
            previous = current
            previous_h = current_h
        end do
        if (present(pair)) then
            ! The last legal elimination row is N-1 even when no joint end exists.
            pair%uh = h_rhs_p(issue%point-1:issue%point)/pivot_p(issue%point-1:issue%point)
            pair%us = rhs_p(issue%point-1:issue%point)/pivot_p(issue%point-1:issue%point)
            if (recording) write(output_unit,'(4(a,i0),3(a,es25.17e3))') "SCF paired index=",orbital_index, &
                " first_h=",pair%first_h," first_s=",pair%first_s," last=",last, &
                " h_tail=",tail_sum(pair%uh)," s_tail=",tail_sum(pair%us)," tol=",tail_tolerance
        end if
        if (last==0) then
            issue%reason = "tail_exhausted"
            return
        end if

        if (present(pair)) then
            call backsolve(pair%hp,pair%hq,h_rhs_p,h_rhs_q,.true.,"homogeneous_inward",current_h+previous_h)
            if (failed) return
            call backsolve(p,q,rhs_p,rhs_q,.false.,"sourced_inward",current+previous)
        else
            call backsolve(p,q,rhs_p,rhs_q,.false.,issue%stage,current+previous)
        end if
        if (failed) return
        issue = radial_issue()
        failed = .false.
    contains
        subroutine backsolve(p,q,rp,rq,homogeneous,stage,tail)
            real(real64), intent(inout) :: p(:),q(:)
            real(real64), intent(in) :: rp(:),rq(:),tail
            logical, intent(in) :: homogeneous
            character(*), intent(in) :: stage
            real(real64) :: residual,terms(5),sp,sq,d,dnext
            integer :: j

            failed = .true.
            q(last) = 0
            issue%reason = "back_substitution"
            if (homogeneous) issue%reason = "homogeneous_back_substitution"
            do j=last-1,match,-1
                issue%point = j
                if (j==last-1) then
                    p(j+1) = rp(j)/pivot_p(j)
                    q(j) = (rq(j)+b(j+1)*p(j+1))/pivot_q(j)
                else
                    p(j+1) = (rp(j)-coupling(j)*q(j+1))/pivot_p(j)
                    q(j) = (rq(j)+(1-hk*radial_derivative_over_radius(j+1))*q(j+1)+b(j+1)*p(j+1))/pivot_q(j)
                end if
                if (.not.all(ieee_is_finite([p(j+1),q(j)]))) return
            end do
            p(last+1:radial_point_count) = 0
            q(last+1:radial_point_count) = 0
            if (recording) then
                residual = 0
                do j=match,last-1
                    d = hk*radial_derivative_over_radius(j)
                    dnext = hk*radial_derivative_over_radius(j+1)
                    sp = 0
                    sq = 0
                    if (.not.homogeneous) then
                        sp = source_p(j)
                        sq = source_q(j)
                    end if
                    terms = [(1+dnext)*p(j+1),a(j+1)*q(j+1),-(1-d)*p(j),a(j)*q(j),-sp]
                    residual = max(residual,relative_residual(terms))
                    terms = [(1-dnext)*q(j+1),b(j+1)*p(j+1),-(1+d)*q(j),b(j)*p(j),-sq]
                    residual = max(residual,relative_residual(terms))
                end do
                write(output_unit,'(2a,3(a,i0),4(a,es16.8e3))') "SCF inward stage=",trim(stage), &
                    " index=",orbital_index," weakest=",weakest," last=",last," pivot_ratio=",min_pivot, &
                    " growth=",growth," residual=",residual," tail=",tail
            end if
            failed = .false.
        end subroutine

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

    ! Do not overflow diagnostic output on an exhausted tail.
    pure real(real64) function tail_sum(values) result(total)
        real(real64), intent(in) :: values(2)

        total = -1
        if (abs(values(1))<=huge(total)-abs(values(2))) total = sum(abs(values))
    end function

    pure logical function tail_ready(has_previous,previous,current,tolerance) result(ready)
        logical, intent(in) :: has_previous
        real(real64), intent(in) :: previous,current,tolerance

        ready = has_previous.and.current<=tolerance
        if (ready) ready = current+previous<=tolerance
    end function

    ! Read-only defects of the combined spinor, before normalization or trimming.
    subroutine report_combination(index,m,last,p,q,alpha,pair)
        use radial_grid_state, only: transformed_grid_step,radial_derivative_over_radius
        use radial_equation_coefficients, only: a=>large_equation_coefficients,b=>small_equation_coefficients
        use radial_dirac_workspace, only: sp=>large_radial_source,sq=>small_radial_source
        use orbital_csf_basis, only: orbital_kappa
        integer, intent(in) :: index,m,last
        real(real64), intent(in) :: p(:),q(:),alpha
        type(paired_tail), intent(in) :: pair
        real(real64) :: hk,d,dn,rp,rq,peak,edge_p,edge_q
        integer :: j,edge,where_peak
        edge = min(pair%first_h,pair%first_s)
        peak = 0
        where_peak = m
        edge_p = 0
        edge_q = 0
        hk = 0.5_real64*transformed_grid_step*real(orbital_kappa(index),real64)
        do j=m,last-1
            d = hk*radial_derivative_over_radius(j)
            dn = hk*radial_derivative_over_radius(j+1)
            rp = (1+dn)*p(j+1)+a(j+1)*q(j+1)-(1-d)*p(j)+a(j)*q(j)-sp(j)
            rq = (1-dn)*q(j+1)+b(j+1)*p(j+1)-(1+d)*q(j)+b(j)*p(j)-sq(j)
            if (j==edge) then
                edge_p = rp
                edge_q = rq
            end if
            if (max(abs(rp),abs(rq))>peak) then
                peak = max(abs(rp),abs(rq))
                where_peak = j
            end if
        end do
        write(output_unit,'(5(a,i0),8(a,es25.17e3))') "SCF combined index=",index," edge=",edge, &
            " interior=",merge(1,0,edge<last)," last=",last," worst=",where_peak, &
            " peak=",peak," edge_rp=",edge_p," edge_rq=",edge_q," edge_p=",p(edge)," edge_q=",q(edge), &
            " last_p=",p(last)," last_q=",q(last)," paired_sum=",sum(abs(pair%us+alpha*pair%uh))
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
