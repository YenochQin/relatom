! Diagnostics on a restored state. Trial buffers are process-private
! workspace. Never accept a trial or advance production damping history.
module scf_radial_assessment
    use iso_fortran_env, only: real64,output_unit
    use ieee_arithmetic, only: ieee_is_finite
    use radial_status, only: positive_finite
    use grasp_parameters, only: max_radial_points
    use relativistic_parameters, only: relativity
    use radial_grid_state, only: radial_grid,radial_point_count,radial_grid_derivative,transformed_grid_step
    use radial_wavefunctions, only: orbitals => current_radial_orbitals
    use orbital_csf_basis, only: orbital_count,orbital_kappa,orbital_energy_parameters
    use radial_equation_defects, only: defect_measure,evaluate_radial_defects
    use radial_potential, only: orbital_y_potential
    use scf_radial_potentials, only: large_exchange_source, small_exchange_source
    use radial_dirac_workspace, only: trial_large_component,trial_small_component,trial_orbital_last_grid_index
    use radial_quadrature_workspace, only: radial_workspace_a,integration_last_index
    use radial_quadrature, only: integrate_radial_grid
    implicit none (type, external)
    private
    public :: assess_orbital
contains
    subroutine assess_orbital(index,complete)
        use solve_radial_eigenvalue_interface, only: solve_radial_eigenvalue
        use calculate_deferred_corrections_interface, only: calculate_deferred_corrections
        integer, intent(in) :: index
        logical, intent(out) :: complete
        integer :: last
        real(real64) :: stored,estimate
        logical :: file_ok,estimate_ok,trial_ok

        complete = .false.
        last = orbitals%last_grid_index(index)
        if (radial_point_count<14.or.last<14) then
            write(output_unit,'(a,i0,a)') "Quality unavailable index=",index," reason=short_grid"
            return
        end if
        stored = orbital_energy_parameters(index)
        estimate = solve_radial_eigenvalue(index)
        call equation_checks(index,last,"stored",stored,file_ok)
        call equation_checks(index,last,"estimated",estimate,estimate_ok)
        orbital_energy_parameters(index) = stored
        if (.not.ieee_is_finite(estimate)) return
        call calculate_deferred_corrections(index)
        call fixed_point(index,trial_ok)
        orbital_energy_parameters(index) = stored
        complete = file_ok.and.estimate_ok.and.trial_ok
    end subroutine

    subroutine equation_checks(index,last,source,binding,valid)
        use build_radial_inhomogeneous_terms_interface, only: solve_inhomogeneous_origin
        use nuclear_model_parameters_state, only: nuclear_model_parameter_count
        integer, intent(in) :: index,last
        character(*), intent(in) :: source
        real(real64), intent(in) :: binding
        logical, intent(out) :: valid
        type(defect_measure) :: discrete,derivative
        real(real64) :: z(last,2),exchange(last,2),p(max_radial_points),q(max_radial_points),origin
        logical :: fallback

        valid = .false.
        if (.not.ieee_is_finite(binding)) then
            write(output_unit,'(a,i0,3a)') "Quality unavailable index=",index," source=",source," reason=binding"
            return
        end if
        z(:,1) = orbitals%large_components(:last,index)
        z(:,2) = orbitals%small_components(:last,index)
        exchange(:,1) = large_exchange_source(:last)
        exchange(:,2) = small_exchange_source(:last)
        call evaluate_radial_defects(radial_grid(:last),radial_grid_derivative(:last),transformed_grid_step, &
            relativity%speed_of_light_au,orbital_kappa(index),binding,z,orbital_y_potential(:last),exchange,discrete,derivative)
        call report_defect(index,source,"discrete",binding,discrete)
        call report_defect(index,source,"derivative",binding,derivative)

        ! All five nonzero-radius samples precede the first propagation step.
        orbital_energy_parameters(index) = binding
        call solve_inhomogeneous_origin(index,orbitals%origin_parameters(index),p,origin,q,fallback)
        if (fallback) then
            write(output_unit,'(a,i0,a)') "Quality unavailable index=",index," reason=origin_solve"
            return
        end if
        if (.not.all(ieee_is_finite([p(:6),q(:6)]))) then
            write(output_unit,'(a,i0,a)') "Quality unavailable index=",index," reason=origin"
            return
        end if
        write(output_unit,'(a,i0,2a,a,i0,a,l1,10(a,es25.17e3))') "Quality origin index=",index, &
            " source=",source," nuclear_parameters=",nuclear_model_parameter_count," fallback=",fallback, &
            " dp2=",z(2,1)-p(2)," dq2=",z(2,2)-q(2)," dp3=",z(3,1)-p(3)," dq3=",z(3,2)-q(3), &
            " dp4=",z(4,1)-p(4)," dq4=",z(4,2)-q(4)," dp5=",z(5,1)-p(5)," dq5=",z(5,2)-q(5), &
            " dp6=",z(6,1)-p(6)," dq6=",z(6,2)-q(6)
        valid = discrete%available.and.derivative%available.and..not.fallback
    end subroutine

    subroutine report_defect(index,source,kind,binding,measure)
        integer, intent(in) :: index
        character(*), intent(in) :: source,kind
        real(real64), intent(in) :: binding
        type(defect_measure), intent(in) :: measure
        integer :: p,q

        if (.not.measure%available) then
            write(output_unit,'(a,i0,6a)') "Quality unavailable index=",index," source=",source," kind=",kind, &
                " reason=invalid_domain_or_scale"
            return
        end if
        p = measure%peak_index(1)
        q = measure%peak_index(2)
        write(output_unit,'(a,i0,4a,4(a,i0),8(a,es25.17e3))') "Quality defect index=",index, &
            " source=",source," kind=",kind," first=",lbound(measure%components,1)," last=",ubound(measure%components,1), &
            " peak_p=",p," peak_q=",q," binding=",binding," magnitude=",measure%magnitude, &
            " scale=",measure%scale," relative=",measure%relative," r_p=",radial_grid(p)," r_q=",radial_grid(q), &
            " value_p=",measure%components(p,1)," value_q=",measure%components(q,2)
    end subroutine

    ! Use the production quadrature, evaluating differences directly.
    real(real64) function spinor_product(x,y) result(value)
        real(real64), intent(in) :: x(:,:),y(:,:)
        integer :: last
        last = size(x,1)
        integration_last_index = last
        radial_workspace_a(:last) = (x(:,1)*y(:,1)+x(:,2)*y(:,2))*radial_grid_derivative(:last)
        call integrate_radial_grid(value)
    end function

    subroutine fixed_point(index,valid)
        use solve_radial_orbital_interface, only: solve_radial_orbital,radial_join
        use radial_trial_control, only: trial_norm
        use radial_status, only: radial_issue
        use scf_iteration_state, only: radial_solution_methods
        integer, intent(in) :: index
        logical, intent(out) :: valid
        type(radial_join) :: join
        type(radial_issue) :: issue
        integer :: match,nodes,reversals,last,old_last
        real(real64) :: trial_length
        logical :: failed

        valid = .false.
        reversals = 0
        ! Probe the requested method once. Guard fallback and history are
        ! deliberately excluded, including for a guarded production run.
        call solve_radial_orbital(index,failed,reversals,match,nodes,.false.,issue,join)
        if (failed) then
            write(output_unit,'(a,i0,a)') "Quality unavailable index=",index," reason=trial_failed"
            return
        end if
        if (join%reset.or.match==0) then
            write(output_unit,'(a,i0,a)') "Quality unavailable index=",index," reason=solve_or_reset"
            return
        end if
        call trial_norm(trial_length,failed)
        if (failed.or..not.ieee_is_finite(orbital_energy_parameters(index))) then
            write(output_unit,'(a,i0,a)') "Quality unavailable index=",index," reason=invalid_trial"
            return
        end if
        if (radial_solution_methods(index)==4.and.abs(trial_length-1)>sqrt(epsilon(trial_length))) then
            write(output_unit,'(a,i0,a)') "Quality unavailable index=",index," reason=method4_norm"
            return
        end if
        last = trial_orbital_last_grid_index
        old_last = orbitals%last_grid_index(index)
        if (.not.all(ieee_is_finite([join%factor,join%homogeneous_jump,join%sourced_jump, &
                join%outward_q,join%inward_q]))) then
            write(output_unit,'(a,i0,a)') "Quality unavailable index=",index," reason=nonfinite_join"
            return
        end if
        if (mod(reversals,2)/=0) then
            join%outward_q = -join%outward_q
            join%inward_q = -join%inward_q
        end if
        ! The inward solve holds the outward P at the join. Its Q=0
        ! boundary belongs to the probe, never to the stored cut-off.
        write(output_unit,'(7(a,i0),9(a,es25.17e3))') "Quality boundary index=",index," match=",match, &
            " saved_last=",old_last," trial_last=",last," grid_last=",radial_point_count, &
            " homogeneous_last=",join%homogeneous_last," sourced_last=",join%sourced_last, &
            " match_p=",trial_large_component(match)," outward_q=",join%outward_q," inward_q=",join%inward_q, &
            " jump_q=",join%inward_q-join%outward_q," trial_end_q=",trial_small_component(last), &
            " saved_end_q=",orbitals%small_components(old_last,index)," factor=",join%factor, &
            " homogeneous_jump=",join%homogeneous_jump," sourced_jump=",join%sourced_jump
        write(output_unit,'(5(a,i0),2(a,es25.17e3))') "Quality trial index=",index," method=",radial_solution_methods(index), &
            " iterations=",join%iterations," reversals=",reversals," nodes=",nodes," norm=",trial_length, &
            " binding=",orbital_energy_parameters(index)
        call projected_distance(index,last,old_last,valid)
    end subroutine

    ! Twice-reorthogonalized QR applies the projector without forming
    ! an inverse. Keep all partners frozen and normalize the saved spinor
    ! separately. Zero extension includes both tails and all partners.
    subroutine projected_distance(index,last,old_last,valid)
        use radial_trial_control, only: trial_scale
        use scf_eta_decomposition, only: eta_measure, measure_eta, report_eta
        use atomic_calculation_state, only: working_tolerance
        use fixed_orbital_flags, only: is_orbital_fixed
        integer, intent(in) :: index,last,old_last
        logical, intent(out) :: valid
        integer :: count_basis,i,j,k,pass,n,phase,shift
        real(real64), allocatable :: basis(:,:,:),old(:,:),candidate(:,:),raw(:,:),difference(:,:)
        real(real64) :: length,overlap,loss,coefficient,raw_norm,unprojected
        type(eta_measure) :: eta
        real(real64) :: cutoff,raw_peak(2),normalized_peak(2)
        character(32) :: reason

        valid = .false.
        n = max(last,old_last)
        do i=1,orbital_count
            if (orbital_kappa(i)==orbital_kappa(index)) n = max(n,orbitals%last_grid_index(i))
        end do
        count_basis = count(orbital_kappa(:orbital_count)==orbital_kappa(index))-1
        allocate(basis(n,2,count_basis),old(n,2),candidate(n,2),raw(n,2),difference(n,2))
        old = 0
        old(:old_last,1) = orbitals%large_components(:old_last,index)
        old(:old_last,2) = orbitals%small_components(:old_last,index)
        raw = 0
        raw(:last,1) = trial_large_component(:last)
        raw(:last,2) = trial_small_component(:last)
        shift = trial_scale(maxval(abs(raw)))
        if (shift/=0) raw = scale(raw,-shift)
        candidate = raw
        reason = "invalid_projection"
        do
            length = spinor_product(old,old)
            if (.not.positive_finite(length,epsilon(length))) exit
            old = old/sqrt(length)
            raw_norm = spinor_product(raw,raw)
            if (.not.positive_finite(raw_norm,tiny(raw_norm))) exit
            raw_norm = sqrt(raw_norm)
            k = 0
            do i=1,orbital_count
                if (i==index.or.orbital_kappa(i)/=orbital_kappa(index)) cycle
                k = k+1
                associate(v=>basis(:,:,k))
                    v = 0
                    j = orbitals%last_grid_index(i)
                    v(:j,1) = orbitals%large_components(:j,i)
                    v(:j,2) = orbitals%small_components(:j,i)
                    coefficient = spinor_product(raw,v)/raw_norm
                    if (.not.ieee_is_finite(coefficient)) then
                        reason = "invalid_overlap"
                        exit
                    end if
                    write(output_unit,'(2(a,i0),a,l1,a,es25.17e3)') "Quality overlap index=",index, &
                        " partner=",i," fixed=",is_orbital_fixed(i)," value=",coefficient
                    do pass=1,2
                        do j=1,k-1
                            coefficient = spinor_product(v,basis(:,:,j))
                            v = v-coefficient*basis(:,:,j)
                        end do
                    end do
                    length = spinor_product(v,v)
                    if (.not.positive_finite(length,epsilon(length))) then
                        reason = "rank_deficient"
                        exit
                    end if
                    v = v/sqrt(length)
                end associate
            end do
            if (reason/="invalid_projection") exit
            do pass=1,2
                do j=1,k
                    coefficient = spinor_product(candidate,basis(:,:,j))
                    candidate = candidate-coefficient*basis(:,:,j)
                end do
            end do
            difference = raw-candidate
            loss = spinor_product(difference,difference)
            length = spinor_product(candidate,candidate)
            if (.not.positive_finite(length,epsilon(length)*raw_norm**2)) exit
            candidate = candidate/sqrt(length)
            overlap = spinor_product(candidate,old)
            if (.not.positive_finite(abs(overlap),epsilon(overlap))) then
                reason = "ambiguous_phase"
                exit
            end if
            phase = merge(-1,1,overlap<0)
            raw_peak = maxval(abs(phase*scale(raw,shift)-old),dim=1)
            difference = phase*raw/raw_norm-old
            normalized_peak = maxval(abs(difference),dim=1)
            unprojected = spinor_product(difference,difference)
            difference = phase*candidate-old
            if (.not.all(ieee_is_finite([loss,unprojected]))) exit
            if (min(loss,unprojected)<0) exit
            cutoff = 0.01_real64*working_tolerance
            call measure_eta(old,phase*candidate,old_last,cutoff,eta)
            if (.not.eta%valid) then
                reason = "invalid_eta"
                exit
            end if
            write(output_unit,'(a,i0,4(a,es25.17e3))') "Quality trial_peak index=",index, &
                " raw_p=",raw_peak(1)," raw_q=",raw_peak(2)," norm_p=",normalized_peak(1)," norm_q=",normalized_peak(2)
            call report_eta(index,old_last,last,cutoff,difference,eta)
            write(output_unit,'(3(a,i0),5(a,es25.17e3))') "Quality fixed_point index=",index," partners=",k, &
                " phase=",phase," normalized_l2=",sqrt(unprojected)," removed_l2=",scale(sqrt(loss),shift)," eta=",eta%full, &
                " max_p=",maxval(abs(difference(:,1)))," max_q=",maxval(abs(difference(:,2)))
            valid = .true.
            exit
        end do
        if (.not.valid) write(output_unit,'(a,i0,2a)') "Quality unavailable index=",index," reason=",trim(reason)
    end subroutine
end module scf_radial_assessment
