module integrate_radial_inward_interface
    use iso_fortran_env, only: real64,output_unit
    use grasp_parameters, only: max_radial_points
    use radial_status, only: radial_issue
    use radial_tail_system, only: homogeneous_tail,tail_system,eliminate,backsolve,tail_ready
    implicit none (type,external)
    private
    public :: integrate_radial_inward, report_combination

    type, public, extends(homogeneous_tail) :: paired_tail
        integer :: first_h=0,first_s=0
        real(real64) :: uh(2),us(2)
    end type
contains
    subroutine integrate_radial_inward(orbital_index,match,p,q,last,failed,issue,recording,pair)
        use atomic_calculation_state, only: working_tolerance
        use radial_grid_state, only: radial_derivative_over_radius
        use radial_equation_coefficients, only: a=>large_equation_coefficients, b=>small_equation_coefficients
        use radial_dirac_workspace, only: source_p=>large_radial_source, source_q=>small_radial_source
        integer, intent(in) :: orbital_index,match
        real(real64), intent(inout) :: p(max_radial_points),q(max_radial_points)
        integer, intent(out) :: last
        logical, intent(out) :: failed
        type(radial_issue), intent(inout) :: issue
        logical, intent(in) :: recording
        type(paired_tail), optional, intent(inout) :: pair
        type(tail_system) :: system
        real(real64) :: min_pivot,growth,row_scale,d,dnext,previous,previous_h,current,current_h,hk,tail_tolerance
        integer :: j,weakest
        character(len(issue%stage)) :: source_stage

        source_stage=issue%stage
        call eliminate(system,orbital_index,match,p,last,failed,issue,pair)
        if (failed.and.issue%reason/="tail_exhausted") return
        hk=system%hk
        tail_tolerance=0.01_real64*working_tolerance
        previous=0
        previous_h=0
        current_h=0
        if (present(pair)) then
            pair%first_h=0
            pair%first_s=0
            source_stage="sourced_inward"
        end if
        min_pivot=huge(min_pivot)
        weakest=match
        growth=0
        do j=match,issue%point
            if (recording) then
                d=hk*radial_derivative_over_radius(j)
                dnext=hk*radial_derivative_over_radius(j+1)
                row_scale=max(abs(1+d),abs(1-dnext),abs(b(j)),abs(b(j+1)))
                call track_pivot(system%pivot_q(j),row_scale,abs(system%pivot_q(j)))
                row_scale=max(abs(1-d),abs(1+dnext),abs(a(j)),abs(a(j+1)))
                call track_pivot(system%pivot_p(j),row_scale,max(abs(system%pivot_p(j)),abs(system%coupling(j))))
            end if
            current=abs(system%rhs_p(j)/system%pivot_p(j))
            if (present(pair)) then
                current_h=abs(system%h_rhs_p(j)/system%pivot_p(j))
                if (tail_ready(j>match,previous_h,current_h,tail_tolerance).and.pair%first_h==0) pair%first_h=j
                if (tail_ready(j>match,previous,current,tail_tolerance).and.pair%first_s==0) pair%first_s=j
            end if
            if (j==issue%point) exit
            previous=current
            previous_h=current_h
        end do
        if (present(pair)) then
            ! The last legal elimination row is N-1 even when no joint end exists.
            pair%uh = system%h_rhs_p(issue%point-1:issue%point)/system%pivot_p(issue%point-1:issue%point)
            pair%us = system%rhs_p(issue%point-1:issue%point)/system%pivot_p(issue%point-1:issue%point)
            if (recording) write(output_unit,'(4(a,i0),3(a,es25.17e3))') "SCF paired index=",orbital_index, &
                " first_h=",pair%first_h," first_s=",pair%first_s," last=",last, &
                " h_tail=",tail_sum(pair%uh)," s_tail=",tail_sum(pair%us)," tol=",tail_tolerance
        end if
        if (failed) return
        if (present(pair)) then
            call backsolve(system,match,last,pair%hp,pair%hq,system%h_rhs_p,system%h_rhs_q,.true.,failed,issue)
            if (failed) return
            if (recording) call report_tail(pair%hp,pair%hq,.true.,"homogeneous_inward",current_h+previous_h)
        end if
        call backsolve(system,match,last,p,q,system%rhs_p,system%rhs_q,.false.,failed,issue)
        if (failed) return
        if (recording) call report_tail(p,q,.false.,source_stage,current+previous)
        issue=radial_issue()
    contains
        subroutine report_tail(p,q,homogeneous,stage,tail)
            real(real64), intent(in) :: p(:),q(:),tail
            logical, intent(in) :: homogeneous
            character(*), intent(in) :: stage
            real(real64) :: residual,terms(5),sp,sq,d,dnext
            integer :: j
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

    ! Read-only defects of the combined spinor, before normalization or trimming.
    subroutine report_combination(index,m,last,p,q,alpha,pair)
        use orbital_csf_basis, only: orbital_kappa
        use radial_grid_state, only: transformed_grid_step,radial_derivative_over_radius
        use radial_equation_coefficients, only: a=>large_equation_coefficients,b=>small_equation_coefficients
        use radial_dirac_workspace, only: sp=>large_radial_source,sq=>small_radial_source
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

    pure real(real64) function relative_residual(terms) result(value)
        real(real64), intent(in) :: terms(:)
        real(real64) :: scaled(size(terms))
        scaled = terms/max(tiny(value),maxval(abs(terms)))
        value = abs(sum(scaled))/max(tiny(value),sum(abs(scaled)))
    end function
end module integrate_radial_inward_interface
