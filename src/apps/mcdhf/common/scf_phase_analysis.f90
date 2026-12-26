! Read-only diagnostics. Ratios of -1 mean that no finite estimate is available.
module scf_phase_analysis
    use iso_fortran_env, only: real64,output_unit
    use ieee_arithmetic, only: ieee_is_finite
    use radial_status, only: positive_finite
    use grasp_parameters, only: orbital_index_radix
    implicit none (type, external)
    private
    public :: parse_probe, valid_probe
    public :: phase_sign, label_sign, finite_ratio, energy_condition, report_match, report_propagation

contains
    ! Each entry selects one regular (not extra) update and one or two
    ! earlier orbital indices. Zero in the last field selects one partner.
    pure subroutine parse_probe(text,site,ok)
        character(*), intent(in) :: text
        integer, intent(out) :: site(4)
        logical, intent(out) :: ok
        integer :: i,start,stop,status

        ok = .false.
        site = 0
        start = 1
        do i=1,4
            stop = index(text(start:),":")+start-1
            if (i==4) stop = len(text)+1
            if (stop<=start) return
            if (verify(text(start:stop-1),"0123456789")/=0) return
            read(text(start:stop-1),*,iostat=status) site(i)
            if (status/=0) return
            start = stop+1
        end do
        ok = all(site(:3)>0).and.site(4)>=0.and.site(3)/=site(4)
    end subroutine

    pure logical function valid_probe(site,order,budget) result(ok)
        integer, intent(in) :: site(4),order(:),budget
        integer :: n
        ok = .false.
        n = site(2)
        if (n<2.or.n>size(order).or.site(1)<1.or.site(1)>budget.or.site(3)==site(4)) return
        ok = any(order(:n-1)==site(3)).and.(site(4)==0.or.any(order(:n-1)==site(4)))
    end function

    pure integer function phase_sign(index,flips) result(sign_value)
        integer, intent(in) :: index,flips(2)
        sign_value = merge(-1,1,index>0.and.any(flips==index))
    end function

    ! Strip the multipole rank. Direct fields contain two orbital factors,
    ! exchange sources three. Repeated occurrences cancel in pairs.
    pure integer function label_sign(label,flips) result(sign_value)
        integer, intent(in) :: label,flips(2)
        integer :: rest
        sign_value = 1
        rest = label/orbital_index_radix
        do while (rest>0)
            sign_value = sign_value*phase_sign(mod(rest,orbital_index_radix),flips)
            rest = rest/orbital_index_radix
        end do
    end function

    pure real(real64) function finite_ratio(a,b) result(value)
        real(real64), intent(in) :: a,b
        value = -1
        if (.not.all(ieee_is_finite([a,b]))) return
        if (b<=0.or.a<0) return
        if (b<1) then
            if (a>huge(a)*b) return
        end if
        value = a/b
    end function

    pure real(real64) function energy_condition(terms,energy) result(value)
        real(real64), intent(in) :: terms(5),energy
        real(real64) :: peak
        value = -1
        if (.not.all(ieee_is_finite(terms)).or..not.ieee_is_finite(energy)) return
        peak = max(maxval(abs(terms)),abs(energy))
        if (peak<=0) return
        value = finite_ratio(sum(abs(terms)/peak),abs(energy)/peak)
    end function

    pure real(real64) function jump_ratio(pair) result(value)
        real(real64), intent(in) :: pair(2)
        real(real64) :: scaled(2)
        value = -1
        if (.not.all(ieee_is_finite(pair))) return
        if (maxval(abs(pair))<=0) return
        scaled = pair/maxval(abs(pair))
        value = abs(scaled(1)-scaled(2))/sum(abs(scaled))
    end function

    ! Use an explicitly labelled discrete sample norm, without touching
    ! the production quadrature workspace. Compare on zero-extended supports.
    subroutine report_match(index,match,ends,h,s,alpha,ph,qh,ps,qs)
        integer, intent(in) :: index,match,ends(2)
        real(real64), intent(in) :: h(2),s(2),alpha,ph(:),qh(:),ps(:),qs(:)
        real(real64) :: factor,peak,nh,ns,combined,combination,p0_ratio,x(2),y(2)
        integer :: j

        factor = max(1.0_real64,abs(alpha))
        peak = max(maxval(abs(ph)),maxval(abs(qh)),maxval(abs(ps)),maxval(abs(qs)))
        combination = -1
        if (positive_finite(peak)) then
            nh = 0
            ns = 0
            combined = 0
            do j=1,size(ph)
                x = ([ph(j),qh(j)]/peak)*(alpha/factor)
                y = ([ps(j),qs(j)]/peak)/factor
                nh = nh+dot_product(x,x)
                ns = ns+dot_product(y,y)
                combined = combined+dot_product(x+y,x+y)
            end do
            combination = finite_ratio(sqrt(nh)+sqrt(ns),sqrt(combined))
        end if
        p0_ratio = finite_ratio(1+abs(alpha),abs(1+alpha))
        write(output_unit,'(4(a,i0),9(a,es25.17e3))') "SCF matching index=",index," match=",match, &
            " h_last=",ends(1)," s_last=",ends(2)," h_out=",h(1)," h_in=",h(2)," s_out=",s(1)," s_in=",s(2), &
            " alpha=",alpha," eta_h=",jump_ratio(h)," eta_s=",jump_ratio(s)," sample_condition=",combination, &
            " origin_condition=",p0_ratio
    end subroutine

    ! M(j) z(j) = (2I-M(j-1)) z(j-1) + source. Accumulate the actual
    ! two-column homogeneous transfer product, renormalizing at each step.
    subroutine report_propagation(index,match)
        use orbital_csf_basis, only: orbital_kappa
        use radial_difference_coefficients, only: scf_origin_last
        use radial_equation_coefficients, only: a=>large_equation_coefficients, b=>small_equation_coefficients
        use radial_grid_state, only: transformed_grid_step,radial_derivative_over_radius
        integer, intent(in) :: index,match
        integer :: j,weakest
        real(real64) :: hk,d,m(2,2),adj(2,2),transfer(2,2),previous(2,2),scale_m,det,rcond,worst,gain,peak
        real(real64), parameter :: unit(2,2)=reshape([1,0,0,1],[2,2])

        hk = 0.5_real64*transformed_grid_step*orbital_kappa(index)
        transfer = unit
        worst = huge(worst)
        weakest = 0
        gain = 0
        do j=scf_origin_last,match
            d = hk*radial_derivative_over_radius(j)
            m = reshape([1+d,b(j),a(j),1-d],[2,2])
            if (j>scf_origin_last) then
                scale_m = maxval(abs(m))
                adj = reshape([1-d,-b(j),-a(j),1+d],[2,2])/scale_m
                det = (m(1,1)/scale_m)*adj(1,1)+(m(1,2)/scale_m)*adj(2,1)
                if (abs(det)<=0) then
                    write(output_unit,'(2(a,i0),a)') "SCF outward index=",index," point=",j," available=F"
                    return
                end if
                rcond = abs(det)/(maxval(sum(abs(m)/scale_m,dim=2))*maxval(sum(abs(adj),dim=2)))
                if (rcond<worst) then
                    worst = rcond
                    weakest = j
                end if
                peak = maxval(abs(previous))
                transfer = matmul(adj,matmul(previous/peak,transfer))
                gain = gain+log(peak)-log(scale_m)-log(abs(det))
                peak = maxval(sum(abs(transfer),dim=2))
                if (peak<=0) then
                    write(output_unit,'(2(a,i0),a)') "SCF outward index=",index," point=",j," available=F"
                    return
                end if
                gain = gain+log(peak)
                transfer = transfer/peak
            end if
            previous = 2*unit-m
        end do
        write(output_unit,'(3(a,i0),a,2(a,es25.17e3))') "SCF outward index=",index," match=",match, &
            " weakest=",weakest," available=T"," min_rcond=",worst," log_gain=",gain
    end subroutine
end module scf_phase_analysis
