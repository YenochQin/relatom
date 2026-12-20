! Read-only diagnostics for an already projected, normalized and phase-aligned trial.
module scf_eta_decomposition
    use iso_fortran_env, only: real64, output_unit
    use ieee_arithmetic, only: ieee_is_finite
    use radial_grid_state, only: radial_grid, radial_grid_derivative, radial_point_count
    use radial_quadrature, only: integrate_radial_grid_terms
    use radial_quadrature_workspace, only: radial_workspace_a, integration_last_index
    implicit none (type, external)
    private
    public :: eta_measure, measure_eta, report_eta

    type eta_measure
        integer :: last_cut = 0
        real(real64) :: full = 0, interior = 0, tail = 0, cut = 0
        real(real64) :: cut_peak(2) = 0
        integer :: peak_inside(2) = 0, peak_outside(2) = 0
        logical :: valid = .false.
    end type
contains
    ! saved is zero beyond saved_last. Use the original union length for
    ! both integrals, including when the trial ends before the saved spinor.
    subroutine measure_eta(saved,trial,saved_last,cutoff,measure)
        real(real64), intent(in) :: saved(:,:),trial(:,:),cutoff
        integer, intent(in) :: saved_last
        type(eta_measure), intent(out) :: measure
        real(real64) :: delta(size(saved,1),2),terms(size(saved,1)),total,inside,outside,trimmed
        real(real64) :: workspace(size(saved,1)+3)
        integer :: n,previous_last,component,last_cut

        measure = eta_measure()
        n = size(saved,1)
        if (size(saved,2)/=2.or.any(shape(saved)/=shape(trial))) return
        if (saved_last<2.or.saved_last>n.or.n>radial_point_count.or.n+3>size(radial_workspace_a)) return
        if (.not.ieee_is_finite(cutoff).or..not.all(ieee_is_finite(saved)).or..not.all(ieee_is_finite(trial))) return
        if (cutoff<=0.or.any(abs(saved(saved_last+1:,:))>0)) return
        last_cut = findloc(abs(trial(:,1))>=cutoff,.true.,dim=1,back=.true.)
        if (last_cut<2) return

        delta = trial-saved
        do component=1,2
            measure%peak_inside(component) = maxloc(abs(delta(:saved_last,component)),dim=1)
            if (n>saved_last) measure%peak_outside(component) = saved_last + &
                maxloc(abs(delta(saved_last+1:,component)),dim=1)
        end do

        previous_last = integration_last_index
        workspace = radial_workspace_a(:n+3)
        integration_last_index = n
        radial_workspace_a(:n) = (delta(:,1)**2+delta(:,2)**2)*radial_grid_derivative(:n)
        call integrate_radial_grid_terms(total,terms)
        inside = sum(terms(:saved_last))
        outside = sum(terms(saved_last+1:))

        ! The production cutoff tests P but clears both P and Q. Do not
        ! normalize again or erase a saved tail missing from the trial.
        delta(last_cut+1:,:) = -saved(last_cut+1:,:)
        measure%cut_peak = maxval(abs(delta),dim=1)
        radial_workspace_a(:n) = (delta(:,1)**2+delta(:,2)**2)*radial_grid_derivative(:n)
        call integrate_radial_grid_terms(trimmed)
        radial_workspace_a(:n+3) = workspace
        integration_last_index = previous_last

        if (.not.all(ieee_is_finite([total,inside,outside,trimmed]))) return
        if (min(total,inside,outside,trimmed)<0) return
        if (abs(total-(inside+outside))>8*n*epsilon(total)*max(total,tiny(total))) return
        measure%last_cut = last_cut
        measure%full = sqrt(total)
        measure%interior = sqrt(inside)
        measure%tail = sqrt(outside)
        measure%cut = sqrt(trimmed)
        measure%valid = .true.
    end subroutine measure_eta

    subroutine report_eta(index,saved_last,trial_last,cutoff,delta,measure)
        integer, intent(in) :: index,saved_last,trial_last
        real(real64), intent(in) :: cutoff,delta(:,:)
        type(eta_measure), intent(in) :: measure
        integer :: i,j,k,l
        real(real64) :: outer(4)

        i = measure%peak_inside(1)
        j = measure%peak_inside(2)
        k = measure%peak_outside(1)
        l = measure%peak_outside(2)
        outer = 0
        if (k>0) outer = [abs(delta(k,1)),abs(delta(l,2)),radial_grid(k),radial_grid(l)]
        write(output_unit,'(9(a,i0),15(a,es25.17e3))') "Quality eta index=",index," union_last=",size(delta,1), &
            " cut_last=",measure%last_cut," missing_trial=",max(0,saved_last-trial_last), &
            " missing_cut=",max(0,saved_last-measure%last_cut)," in_ip=",i," in_iq=",j," tail_ip=",k," tail_iq=",l, &
            " cutoff=",cutoff," full=",measure%full," interior=",measure%interior," tail=",measure%tail," cut=",measure%cut, &
            " in_p=",abs(delta(i,1))," in_q=",abs(delta(j,2))," in_rp=",radial_grid(i)," in_rq=",radial_grid(j), &
            " tail_p=",outer(1)," tail_q=",outer(2)," tail_rp=",outer(3)," tail_rq=",outer(4), &
            " cut_p=",measure%cut_peak(1)," cut_q=",measure%cut_peak(2)
    end subroutine report_eta
end module scf_eta_decomposition
