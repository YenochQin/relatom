! Synthetic rows and columns only. No SCF loop or input files.
program radial_boundaries
    use iso_fortran_env, only: real64
    use ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_negative_inf
    use ieee_exceptions, only: ieee_get_flag, ieee_invalid, ieee_overflow, ieee_divide_by_zero
    use grasp_parameters, only: n=>max_radial_points
    use radial_status, only: positive_finite, radial_issue, match_problem, binding_problem
    use scf_occupations, only: check_occupations
    use radial_grid_state, only: radial_grid,radial_grid_derivative,radial_derivative_over_radius, &
        radial_point_count,transformed_grid_step
    use radial_equation_coefficients, only: large_equation_coefficients, small_equation_coefficients
    use radial_dirac_workspace, only: large_radial_source, small_radial_source, trial_large_component, trial_small_component, &
        trial_orbital_last_grid_index, trial_large_origin_parameter
    use relativistic_parameters, only: initialize_relativity
    use atomic_calculation_state, only: working_tolerance
    use orbital_csf_basis, only: orbital_kappa,orbital_count,orbital_energy_parameters
    use fixed_orbital_flags, only: is_orbital_fixed
    use scf_iteration_state, only: orbital_occupation_weights
    use integrate_radial_inward_interface, only: paired_tail
    implicit none (type, external)
    integer, parameter :: tail_match = 7
    type(paired_tail) :: pair
    real(real64) :: tail_p(n),tail_q(n)
    integer :: tail_last
    type(radial_issue) :: issue
    logical :: failed,raised
    real(real64), parameter :: one=1.0_real64
    real(real64) :: nan

    nan = ieee_value(one,ieee_quiet_nan)
    if (positive_finite(nan,tiny(one))) error stop "NaN passed pivot check"
    if (positive_finite(abs(nan),epsilon(one))) error stop "NaN passed norm check"
    if (positive_finite(tiny(one),tiny(one))) error stop "threshold equality"
    if (.not.positive_finite(one,epsilon(one))) error stop "ordinary positive norm"
    working_tolerance = 1.e-8_real64
    orbital_count = 2
    orbital_kappa(:2) = 1
    is_orbital_fixed(:2) = [.true.,.false.]
    orbital_occupation_weights(:2) = 0
    call check_occupations(issue)
    if (issue%orbital/=2) error stop "zero varied occupation"
    orbital_occupation_weights(2) = nan
    call check_occupations(issue)
    if (issue%stage/="occupation") error stop "NaN occupation"
    orbital_occupation_weights(2) = 2.e-9_real64
    call check_occupations(issue)
    if (issue%stage/="") error stop "weak occupation"
    if (binding_problem(ieee_value(one,ieee_negative_inf),3,2*one,.true.)=="") error stop "negative infinity"
    if (binding_problem(-one,3,2*one,.true.)/="") error stop "raw lower reset"
    if (binding_problem(2*one,3,2*one,.false.)/="no_decaying_tail") error stop "binding threshold"
    if (binding_problem(3*one,4,2*one,.false.)=="") error stop "variation threshold"
    if (binding_problem(0.0_real64,3,2*one,.false.)=="") error stop "unbound"
    call check_tail()
    call check_scaling()
    call check_projection()
    call check_paired_tail()
    call ieee_get_flag(ieee_invalid,raised)
    if (raised) error stop "invalid arithmetic"
    call ieee_get_flag(ieee_divide_by_zero,raised)
    if (raised) error stop "zero division"
    call ieee_get_flag(ieee_overflow,raised)
    if (raised) error stop "overflow"
contains
    subroutine check_tail()
        use radial_potential, only: orbital_y_potential
        use radial_dirac_coefficients, only: calculate_radial_dirac_coefficients
        use integrate_radial_inward_interface, only: integrate_radial_inward
        use integrate_radial_outward_interface, only: integrate_radial_outward
        real(real64) :: p(n),q(n)
        integer :: last,m
        character(32) :: reason

        radial_point_count = 12
        call initialize_relativity(5.0_real64)
        transformed_grid_step = one
        radial_grid_derivative = one
        radial_derivative_over_radius = one
        orbital_energy_parameters(1) = one
        orbital_y_potential = 2
        call calculate_radial_dirac_coefficients(1,m,reason)
        if (m/=0.or.reason/="no_sign_change") error stop "no turn"
        orbital_y_potential(2:) = 0
        call calculate_radial_dirac_coefficients(1,m,reason)
        if (m/=2.or.reason/="inside_origin") error stop "early turn"
        orbital_y_potential(2:10) = 2
        call calculate_radial_dirac_coefficients(1,m,reason)
        if (m/=11.or.reason/="insufficient_tail") error stop "late turn"
        orbital_y_potential(10) = 0
        call calculate_radial_dirac_coefficients(1,m,reason)
        if (m/=10.or.reason/="") error stop "last legal turn"
        if (match_problem(n,n)=="") error stop "capacity endpoint"
        p = 0
        q = 0
        call integrate_radial_outward(1,11,p,q,failed)
        if (.not.failed) error stop "outward grid"
        call integrate_radial_inward(1,12,p,q,last,failed,issue,.false.)
        if (.not.failed.or.issue%reason/="insufficient_tail") error stop "inward grid"
        large_equation_coefficients = 0
        small_equation_coefficients = 0
        large_radial_source = 0
        small_radial_source = 0
        radial_derivative_over_radius = 0
        call integrate_radial_inward(1,10,p,q,last,failed,issue,.false.)
        if (failed.or.last/=11) error stop "natural decay at last row"
        radial_derivative_over_radius(7) = -2
        call integrate_radial_inward(1,7,p,q,last,failed,issue,.false.)
        if (.not.failed.or.issue%reason/="small_pivot".or.issue%point/=7) error stop "zero Q pivot"
        radial_derivative_over_radius = 0
        large_equation_coefficients(7) = 1
        small_equation_coefficients(8) = -1
        call integrate_radial_inward(1,7,p,q,last,failed,issue,.false.)
        if (.not.failed.or.issue%reason/="large_pivot") error stop "zero P pivot"
        small_equation_coefficients(8) = nan
        call integrate_radial_inward(1,7,p,q,last,failed,issue,.false.)
        if (.not.failed.or.issue%reason/="nonfinite_row") error stop "nonfinite row"
        large_equation_coefficients = 0
        small_equation_coefficients = 0
        p(7) = 1
        call integrate_radial_inward(1,7,p,q,last,failed,issue,.false.)
        if (.not.failed.or.issue%reason/="tail_exhausted".or.issue%point/=11) error stop "short grid"
        radial_point_count = n
        call integrate_radial_inward(1,7,p,q,last,failed,issue,.false.)
        if (.not.failed.or.issue%reason/="tail_exhausted".or.issue%point/=n-1) error stop "full grid"
    end subroutine

    subroutine check_paired_tail()
        use iso_fortran_env, only: int64
        use ieee_arithmetic, only: ieee_is_finite
        use integrate_radial_inward_interface, only: report_combination
        use radial_equation_coefficients, only: a=>large_equation_coefficients, b=>small_equation_coefficients
        use radial_dirac_workspace, only: sp=>large_radial_source, sq=>small_radial_source
        real(real64), parameter :: alpha = -1.e8_real64, d = 0.125_real64, zero = 0.0_real64
        real(real64) :: x(n),y(n),reference(4*n),candidate(4*n),rp,rq,tau
        integer :: j,expected,known

        radial_point_count = 40
        transformed_grid_step = 0.05_real64
        working_tolerance = transformed_grid_step**6
        tau = 0.01_real64*working_tolerance
        orbital_kappa(1) = 5
        radial_derivative_over_radius = 1
        a = 0
        b = 0
        sp = 0
        sq = 0

        call solve_pair(zero,zero)
        if (failed.or.tail_last/=tail_match+1.or.pair%first_h/=tail_last.or.pair%first_s/=tail_last) error stop "simultaneous"
        call solve_pair(4*tau,zero)
        if (failed.or.pair%first_s/=tail_match+1.or.pair%first_h/=tail_last.or.tail_last<=tail_match+1) &
            error stop "long homogeneous"
        known = tail_last
        call solve_pair(zero,4*tau)
        if (failed.or.pair%first_h/=tail_match+1.or.pair%first_s/=known.or.tail_last/=known) error stop "long sourced"

        ! The sourced column first passes at tail_match+1 but fails again exactly when h first passes.
        sp(known) = 6*tau
        call solve_pair(4*tau,zero)
        if (failed.or.pair%first_s/=tail_match+1.or.pair%first_h/=known.or.tail_last<=known) error stop "stale first hit"
        radial_point_count = known+1
        call solve_pair(4*tau,zero)
        if (.not.failed.or.tail_last/=0.or.issue%stage/="paired_inward".or.issue%reason/="tail_exhausted".or. &
            issue%point/=known) error stop "disjoint pass windows"
        sp = 0
        call solve_pair(4*tau,zero)
        if (failed.or.tail_last/=known) error stop "last legal row"
        call solve_pair(nan,zero)
        if (.not.failed.or.issue%reason/="nonfinite_h_rhs") error stop "nonfinite homogeneous boundary"
        radial_derivative_over_radius(tail_match) = -8
        call solve_pair(4*tau,zero)
        if (.not.failed.or.issue%reason/="small_pivot".or.issue%point/=tail_match) error stop "shared pivot"

        radial_point_count = 100
        radial_derivative_over_radius = 1
        a = -2.5_real64
        b = -0.01_real64
        sp(18:32) = 0.01_real64
        sq(20:35) = -0.001_real64
        call solve_pair(1.e-8_real64,1.0_real64)
        if (failed.or.pair%first_h>=tail_last) error stop "coupled test setup"
        expected = tail_last
        reference = [tail_p,tail_q,pair%hp,pair%hq]
        call solve_pair(1.e-8_real64,1.0_real64,.true.)
        if (failed.or.tail_last/=expected) error stop "recorded solve"
        candidate = [tail_p,tail_q,pair%hp,pair%hq]
        if (any(transfer(candidate,0_int64,4*n)/=transfer(reference,0_int64,4*n))) error stop "trace changed output"

        ! Large multiplier exposes zero-padding or a missing backsolve at the first h hit.
        x = tail_p+alpha*pair%hp
        y = tail_q+alpha*pair%hq
        call report_combination(1,tail_match,tail_last,x,y,alpha,pair)
        do j=tail_match,tail_last-1
            rp = (1+d)*x(j+1)+a(j+1)*y(j+1)-(1-d)*x(j)+a(j)*y(j)-sp(j)
            rq = (1-d)*y(j+1)+b(j+1)*x(j+1)-(1+d)*y(j)+b(j)*x(j)-sq(j)
            if (.not.all(ieee_is_finite([rp,rq]))) error stop "nonfinite combination"
            if (max(abs(rp),abs(rq))>64*epsilon(d)) error stop "combined equation"
        end do
    end subroutine

    subroutine solve_pair(h,s,record)
        use integrate_radial_inward_interface, only: integrate_radial_inward
        real(real64), intent(in) :: h,s
        logical, optional, intent(in) :: record
        logical :: trace

        trace = .false.
        if (present(record)) trace = record
        tail_p = 1
        tail_q = 1
        pair%hp = 1
        pair%hq = 1
        tail_p(tail_match) = s
        pair%hp(tail_match) = h
        issue = radial_issue()
        call integrate_radial_inward(1,tail_match,tail_p,tail_q,tail_last,failed,issue,trace,pair)
        if (failed) return
        if (abs(tail_p(tail_match)-s)+abs(pair%hp(tail_match)-h)>0) error stop "lost match input"
        if (abs(tail_q(tail_last))+abs(pair%hq(tail_last))>0) error stop "end Q"
        if (maxval(abs([tail_p(tail_last+1:radial_point_count),tail_q(tail_last+1:radial_point_count), &
                pair%hp(tail_last+1:radial_point_count),pair%hq(tail_last+1:radial_point_count)]))>0) error stop "padding"
        if (max(sum(abs(pair%uh)),sum(abs(pair%us)))>0.01_real64*working_tolerance) error stop "tail tolerance"
    end subroutine

    subroutine check_scaling()
        use radial_trial_control, only: trial_norm,normalize_trial
        use radial_quadrature_weights, only: endpoint_weight,odd_interior_weight,middle_weight,shared_endpoint_weight
        use scf_diagnostics, only: extension_probability
        integer :: e,point
        real(real64) :: old(4,2),new(4,2)
        real(real64) :: length

        radial_grid(:3) = [0,1,2]
        radial_grid_derivative = 1
        endpoint_weight = 0
        odd_interior_weight = 0
        middle_weight = 0
        shared_endpoint_weight = 0
        trial_orbital_last_grid_index = 3
        trial_small_component = 0
        trial_large_component = 0
        do e=-800,800,800
            trial_large_component(2:3) = scale(one,e)
            trial_large_origin_parameter = scale(one,e)
            call trial_norm(length,failed)
            if (failed.or.abs(length-scale(one,e))>0) error stop "scaled norm"
            if (abs(trial_large_component(2)-scale(one,e))>0) error stop "raw trial mutated"
            call normalize_trial(length)
            if (abs(trial_large_component(2)-one)+abs(trial_large_origin_parameter-one)>0) error stop "normalized"
        end do
        trial_large_component = 0
        call trial_norm(length,failed)
        if (.not.failed) error stop "zero norm"
        trial_small_component(2) = nan
        call trial_norm(length,failed,point)
        if (.not.failed.or.point/=2) error stop "nonfinite Q"
        old = 0
        new = 0
        new(2:4,1) = [50,2,4]
        length = extension_probability([0.0_real64,one,2*one,3*one],old,new,2)
        if (abs(length-12)>0) error stop "extension included shared endpoint"
    end subroutine

    subroutine check_projection()
        use radial_wavefunctions, only: set=>current_radial_orbitals,allocate_radial_orbital_set
        use scf_orbital_order, only: orbital_update_order
        use correlation_orbital_flags, only: is_correlation_orbital
        use orthogonalize_same_kappa_orbitals_interface, only: orthogonalize_same_kappa_orbitals
        integer :: status

        call allocate_radial_orbital_set(set,2,status)
        if (status/=0) error stop "allocation"
        set%last_grid_index = 3
        set%large_components(2:3,:) = 1
        orbital_update_order(:2) = [1,2]
        is_correlation_orbital(:2) = .false.
        orbital_energy_parameters(2) = 0
        call orthogonalize_same_kappa_orbitals(2,2,.true.,issue)
        if (issue%reason/="invalid_sort_denominator") error stop "sort"
        call orthogonalize_same_kappa_orbitals(2,2,.false.,issue)
        if (issue%reason/="invalid_projected_norm") error stop "dependent column"
        set%small_components(2:3,2) = one
        call orthogonalize_same_kappa_orbitals(2,2,.false.,issue)
        if (issue%reason/="empty_tail") error stop "zero P tail"
        set%large_components(2:3,2) = one
        set%large_components(3,2) = one+1.e-10_real64
        set%small_components(2:3,2) = 1.e-10_real64
        call orthogonalize_same_kappa_orbitals(2,2,.false.,issue,.true.)
        if (issue%stage/="") error stop "finite small projection"
        deallocate(set)
    end subroutine
end program
