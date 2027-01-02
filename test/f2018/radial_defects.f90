program radial_defects
    use iso_fortran_env, only: real64
    use ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use radial_equation_defects, only: evaluate_radial_defects, defect_measure
    implicit none (type, external)
    real(real64) :: coarse(2),fine(2)

    call manufactured(33,.false.,coarse)
    call manufactured(33,.true.,coarse)
    call manufactured(65,.true.,fine)
    if (any(fine >= coarse)) error stop "grid refinement"
    print *, "coarse and fine interior defects",coarse,fine
    call check_origin_blocks()
    call check_correction()
    call check_integrators()
    print *, "PASS: radial defects, refinement and production interval signs"

contains
    subroutine manufactured(n,oscillatory,errors)
        integer, intent(in) :: n
        logical, intent(in) :: oscillatory
        real(real64), intent(out) :: errors(2)
        real(real64), parameter :: c=5,energy=2
        integer, parameter :: kappa=-2
        real(real64) :: r(n),dr(n),x(n,2),z(n,2),y(n),h,t,dt(2),saved(n,2),increment,gap(2)
        type(defect_measure) :: intervals,centers,shifted_intervals,shifted_centers
        integer :: i,point

        h = 1.0_real64/(n-1)
        do i=1,n
            t = (i-1)*h
            r(i) = t+t*t/2
            dr(i) = 1+t
            y(i) = 1+t*t
            z(i,:) = [t+t**3,t**2]
            dt = [1+3*t*t,2*t]
            if (oscillatory) then
                z(i,:) = [sin(24*t),sin(16*t)]
                dt = [24*cos(24*t),16*cos(16*t)]
            end if
            ! Manufactured nonzero sources from analytic derivatives on a nonlinear grid.
            x(i,1) = ((2*c*c-energy)*r(i)+y(i))*z(i,2)/c-kappa*z(i,1)-r(i)*dt(1)/dr(i)
            x(i,2) = (energy*r(i)-y(i))*z(i,1)/c+kappa*z(i,2)-r(i)*dt(2)/dr(i)
        end do
        saved = z
        call evaluate_radial_defects(r,dr,h,c,kappa,energy,z,y,x,intervals,centers)
        if (.not.intervals%available .or. .not.centers%available) error stop "missing measure"
        if (maxval(abs(saved-z))>0) error stop "input changed"
        if (lbound(intervals%components,1)/=6 .or. ubound(intervals%components,1)/=n-1) error stop "interval domain"
        if (lbound(centers%components,1)/=7 .or. ubound(centers%components,1)/=n-6) error stop "center domain"
        errors = [norm2(intervals%components(6:n-3,:)),centers%magnitude]
        ! Vary only the stored binding parameter. Its pointwise signature is
        ! (Q,-P) delta_energy / c, with the same trapezoid in the interval rows.
        call evaluate_radial_defects(r,dr,h,c,kappa,energy+1,z,y,x,shifted_intervals,shifted_centers)
        do i=7,n-6
            if (maxval(abs(shifted_centers%components(i,:)-centers%components(i,:)- &
                [z(i,2),-z(i,1)]/c))>1.0e-13_real64) error stop "derivative binding sign"
            if (maxval(abs(shifted_intervals%components(i,:)-intervals%components(i,:)-h/(2*c)* &
                (dr(i)*[z(i,2),-z(i,1)]+dr(i+1)*[z(i+1,2),-z(i+1,1)])))>1.0e-13_real64) &
                error stop "interval binding sign"
            if (i<n-6) then
                ! Unknown fields cancel between the two residuals. In the cubic
                ! case the 13-point and corrected trapezoid formulas agree.
                gap = intervals%components(i,:)-h/2*(dr(i)*centers%components(i,:)+ &
                    dr(i+1)*centers%components(i+1,:))
                if (.not.oscillatory .and. maxval(abs(gap))>1.0e-13_real64) error stop "stencil gap"
            end if
        end do
        if (oscillatory) return
        if (maxval(errors)>1.0e-12_real64) error stop "cubic interior"
        ! The last two intervals have no deferred correction.
        if (maxval(abs(intervals%components(n-2:n-1,1)+h**3/2))>1.0e-13_real64) error stop "tail"
        point = n/2
        increment = 1.0e-4_real64
        x(point,2) = x(point,2)+increment
        call evaluate_radial_defects(r,dr,h,c,kappa,energy,z,y,x,intervals,centers)
        if (centers%peak_index(2)/=point) error stop "source location"
        if (abs(centers%components(point,2)-increment/r(point))>1.0e-13_real64) error stop "exchange sign"
        if (abs(centers%magnitude-c*increment/r(point)*sqrt(h*dr(point)))>1.0e-12_real64) error stop "radial norm"
        if (maxval(abs(intervals%components(point-1:point,2)-h*dr(point)*increment/(2*r(point)))) &
            >1.0e-13_real64) error stop "interval source"
        x(point,2) = x(point,2)-increment
        do i=1,2
            z = saved
            z(point,i) = z(point,i)+increment
            call evaluate_radial_defects(r,dr,h,c,kappa,energy,z,y,x,intervals,centers)
            if (centers%magnitude<increment .or. abs(centers%peak_index(i)-point)/=1) error stop "spinor perturbation"
        end do
        call evaluate_radial_defects(r(:13),dr(:13),h,c,kappa,energy,z(:13,:),y(:13),x(:13,:),intervals,centers)
        if (.not.intervals%available .or. centers%available) error stop "short domain"
        r(4) = r(3)
        call evaluate_radial_defects(r,dr,h,c,kappa,energy,z,y,x,intervals,centers)
        if (intervals%available .or. centers%available) error stop "repeated radius"
        r(4) = 3*h+(3*h)**2/2
        z = 0
        call evaluate_radial_defects(r,dr,h,c,kappa,energy,z,y,x,intervals,centers)
        if (intervals%available .or. centers%available) error stop "empty orbital"
        z(2,1) = 1
        call evaluate_radial_defects(r(:4),dr(:4),h,c,kappa,energy,z(:4,:),y(:4),0*x(:4,:),intervals,centers)
        if (intervals%available .or. centers%available) error stop "zero in-domain scale"
        z = saved
        y(3) = ieee_value(h,ieee_quiet_nan)
        call evaluate_radial_defects(r,dr,h,c,kappa,energy,z,y,x,intervals,centers)
        if (intervals%available .or. centers%available) error stop "nonfinite field"
    end subroutine

    subroutine check_origin_blocks()
        use radial_origin_blocks, only: solve_origin_blocks, origin_relative_tolerance
        real(real64) :: a(10,10), rhs(10), x(10), exact(10)
        integer :: i
        logical :: failed

        ! Noncontracting diagonal Picard blocks, with a tiny second component.
        a = 0
        do i=1,5
            a(i,i) = 3.5_real64
            a(i+5,i+5) = 1
            a(i,i+5) = 0.2_real64
            a(i+5,i) = -1.e-13_real64
        end do
        exact(:5) = [1,2,3,4,5]
        exact(6:) = exact(:5)*1.e-12_real64
        rhs = matmul(a,exact)
        call solve_origin_blocks(a,rhs,[1.0_real64,0.0_real64],x,failed)
        if (failed) error stop "origin block solve"
        if (maxval(abs((x-exact)/exact))>origin_relative_tolerance) error stop "component accuracy"
        call solve_origin_blocks(a,0*rhs,[0.0_real64,0.0_real64],x,failed)
        if (failed.or.any(abs(x)>0)) error stop "zero origin"
        a(6,1) = 20
        call solve_origin_blocks(a,rhs,[1.0_real64,0.0_real64],x,failed)
        if (.not.failed) error stop "noncontracting map"
        a(1,1) = 0
        call solve_origin_blocks(a,rhs,[1.0_real64,0.0_real64],x,failed)
        if (.not.failed) error stop "singular block"
    end subroutine

    subroutine check_correction()
        use calculate_deferred_corrections_interface, only: deferred_correction
        real(real64) :: z(12), t(12), want
        integer :: i,n

        ! A sixth-order-only stencil would miss the seventh moment.
        t = [(real(i,real64)-6.5_real64,i=1,12)]
        do n=1,8
            z = t**n
            want = z(7)-z(6)-0.5_real64*n*(t(7)**(n-1)+t(6)**(n-1))
            if (abs(deferred_correction(z,6)-want)>1.e-12_real64) error stop "DEFCOR moment"
        end do
        z = t**7
        want = (z(9)-z(4)-15*(z(8)-z(5))+40*(z(7)-z(6)))/120
        if (abs(deferred_correction(z(:9),6)-want)>1.e-12_real64) error stop "one-sided support"
        if (abs(deferred_correction(z,5))+abs(deferred_correction(z,10))>0) error stop "outside support"
    end subroutine

    subroutine check_integrators()
        use grasp_parameters, only: n=>max_radial_points
        use relativistic_parameters, only: relativity, initialize_relativity
        use atomic_calculation_state, only: working_tolerance
        use radial_dirac_workspace, only: large_deferred_correction, small_deferred_correction
        use radial_grid_state, only: radial_point_count,transformed_grid_step,radial_derivative_over_radius, &
            radial_grid_derivative
        use orbital_csf_basis, only: orbital_kappa,orbital_energy_parameters
        use radial_potential, only: orbital_y_potential
        use scf_radial_potentials, only: large_exchange_source, small_exchange_source
        use radial_status, only: radial_issue
        use radial_dirac_coefficients, only: calculate_radial_dirac_coefficients
        use build_radial_inhomogeneous_terms_interface, only: build_radial_inhomogeneous_terms
        use integrate_radial_inward_interface, only: integrate_radial_inward
        use integrate_radial_outward_interface, only: integrate_radial_outward
        use radial_wavefunctions, only: orbitals=>current_radial_orbitals, allocate_radial_orbital_set
        use calculate_deferred_corrections_interface, only: calculate_deferred_corrections
        real(real64) :: r(n),dr(n),x(n,2),z(n,2),h
        type(defect_measure) :: intervals,centers
        type(radial_issue) :: issue
        integer :: i,match,last,status
        logical :: failed

        h = 0.125_real64
        radial_point_count = n
        transformed_grid_step = h
        call initialize_relativity(5.0_real64)
        working_tolerance = 1.0e-8_real64
        orbital_kappa(1) = 1
        orbital_energy_parameters(1) = 1
        orbital_y_potential = 2
        dr = 1
        radial_grid_derivative(:n) = dr
        r = [(h*(i-1),i=1,n)]
        radial_derivative_over_radius(2:n) = 1/r(2:)
        large_exchange_source = r*exp(-r)
        small_exchange_source = -r**2*exp(-r)
        x(:,1) = large_exchange_source
        x(:,2) = small_exchange_source
        large_deferred_correction = 0
        small_deferred_correction = 0
        call calculate_radial_dirac_coefficients(1,match,issue%reason)
        if (issue%reason/="") error stop "invalid coefficient field"
        if (match<17 .or. match>18) error stop "turning point"
        call build_radial_inhomogeneous_terms()
        z = 0
        z(2:6,1) = r(2:6)**2
        z(2:6,2) = r(2:6)
        call integrate_radial_outward(1,6,z(:,1),z(:,2),failed)
        if (.not.failed) error stop "match inside origin panel"
        call integrate_radial_outward(1,match,z(:,1),z(:,2),failed)
        if (failed) error stop "outward integration"
        if (any(abs(z(2:6,1)-r(2:6)**2)>0) .or. any(abs(z(2:6,2)-r(2:6))>0)) error stop "T6 overwritten"
        issue%stage = "sourced_inward"
        call integrate_radial_inward(1,match,z(:,1),z(:,2),last,failed,issue,.true.)
        if (failed) error stop "inward integration"
        if (match<5 .or. last<=match+3 .or. abs(z(last,2))>0) error stop "test domain"
        call evaluate_radial_defects(r(:last),dr(:last),h,relativity%speed_of_light_au,1,1.0_real64,z(:last,:), &
            orbital_y_potential(:last),x(:last,:),intervals,centers)
        if (.not.intervals%available) error stop "missing production interior"
        ! The solve used zero deferred correction. Add back the independently
        ! reconstructed production correction for the saved, nonzero spinor.
        call allocate_radial_orbital_set(orbitals,1,status)
        if (status/=0) error stop "fixture allocation"
        orbitals%large_components(:,1) = z(:,1)
        orbitals%small_components(:,1) = z(:,2)
        orbitals%last_grid_index(1) = last
        call calculate_deferred_corrections(1)
        intervals%components(:,1) = intervals%components(:,1)+large_deferred_correction(6:last-1)
        intervals%components(:,2) = intervals%components(:,2)+small_deferred_correction(6:last-1)
        ! The inward pass overwrites Q(match), so the incoming interval has a real jump.
        if (maxval(abs(intervals%components(6:match-2,:)))>1.0e-12_real64) error stop "outward"
        if (maxval(abs(intervals%components(match:last-1,:)))>1.0e-12_real64) error stop "inward"
        if (maxval(abs(intervals%components(match-1,:)))<1.0e-8_real64) error stop "missing jump"
        deallocate(orbitals)
    end subroutine
end program
