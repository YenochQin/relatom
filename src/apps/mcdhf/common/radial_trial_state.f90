! Optional method-4 retry on an unchanged potential, before SC_error or damping history is updated.
module radial_trial_state
    use, intrinsic :: iso_fortran_env, only: real64, output_unit
    use grasp_parameters, only: max_radial_points
    use orbital_csf_basis, only: orbital_energy_parameters
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use radial_dirac_workspace, only: trial_large_component, trial_small_component, trial_orbital_last_grid_index, &
        trial_large_origin_parameter, trial_small_origin_parameter
    use scf_iteration_state, only: radial_update_history, radial_history, radial_solution_methods
    use radial_quadrature_workspace, only: radial_workspace_a, integration_last_index
    use radial_grid_state, only: radial_grid_derivative, radial_point_count
    use radial_status, only: radial_issue, positive_finite
    use radial_quadrature, only: integrate_radial_grid
    use scf_policy, only: guarded_radial_updates
    use correlation_orbital_flags, only: is_correlation_orbital
    implicit none (type, external)
    private
    public :: trial_norm, normalize_trial, trial_scale, record_radial_risk, align_damped_trial, guard_decision

    public :: attempt, failure_sync, interior_oscillation, saved_trial, save_trial, restore_trial
    abstract interface
        subroutine guard_decision(flag)
            implicit none (type, external)
            logical, intent(inout) :: flag
        end subroutine
        subroutine failure_sync(issue)
            import radial_issue
            implicit none (type, external)
            type(radial_issue), intent(inout) :: issue
        end subroutine
    end interface

    type :: saved_trial
        integer :: last,match,nodes,reversals
        real(real64) :: energy,origin,small_origin
        real(real64) :: large(max_radial_points),small(max_radial_points)
    end type
contains

    subroutine record_radial_risk(history, norm, oscillation, retry)
        type(radial_update_history), intent(inout) :: history
        real(real64), intent(in) :: norm, oscillation
        logical, intent(out) :: retry

        ! For an alternating mode the deferred correction contributes 7/15
        ! before normalization. Require persistence to ignore startup transients.
        if (norm < 7.0_real64/15.0_real64) then
            history%small_norm_count = history%small_norm_count + 1
            if (history%previous_oscillation > 0.0_real64 .and. oscillation > history%previous_oscillation) then
                history%growth_count = history%growth_count+1
            else
                history%growth_count = 0
            end if
        else
            history%small_norm_count = 0
            history%growth_count = 0
        end if
        history%previous_oscillation = oscillation
        retry = history%prefer_variation .or. (history%small_norm_count >= 5 .and. history%growth_count >= 3)
    end subroutine record_radial_risk

    real(real64) function interior_oscillation(match,norm) result(amplitude)
        integer, intent(in) :: match
        real(real64), intent(in) :: norm
        real(real64), parameter :: weights(9) = real([1,-8,28,-56,70,-56,28,-8,1],real64)/256
        integer :: i, first, last

        first = max(5,match/3)
        last = min(trial_orbital_last_grid_index-4,2*match/3)
        amplitude = 0.0_real64
        if (last < first) return
        if (trial_scale(norm)/=0) then
            do i=first,last
                amplitude = amplitude + sum(weights*(trial_large_component(i-4:i+4)/norm))**2 &
                    + sum(weights*(trial_small_component(i-4:i+4)/norm))**2
            end do
            amplitude = sqrt(amplitude/(last-first+1))
        else
            do i=first,last
                amplitude = amplitude + sum(weights*trial_large_component(i-4:i+4))**2 &
                    + sum(weights*trial_small_component(i-4:i+4))**2
            end do
            amplitude = sqrt(amplitude/(last-first+1))/norm
        end if
    end function interior_oscillation

    ! Leave over 100 binary exponents for grid weights, quadrature and reduction.
    pure integer function trial_scale(peak) result(shift)
        real(real64), intent(in) :: peak
        integer, parameter :: ordinary = (maxexponent(1.0_real64)-124)/2

        shift = exponent(peak)
        if (abs(shift)<=ordinary) shift = 0
    end function

    ! Keep ordinary quadrature order. On extreme columns rescale only
    ! the integrand; the unnormalized spinor is still used by SC_error.
    subroutine trial_norm(length, failed, point)
        real(real64), intent(out) :: length
        logical, intent(out) :: failed
        integer, optional, intent(out) :: point
        integer :: last,shift,j
        real(real64) :: peak,squared

        failed = .true.
        length = 0
        last = trial_orbital_last_grid_index
        if (present(point)) point = last
        if (last < 3 .or. last > radial_point_count .or. last>size(trial_large_component)) return
        if (present(point)) point = 1
        if (.not.ieee_is_finite(trial_large_origin_parameter)) return
        do j=1,last
            if (.not.ieee_is_finite(trial_large_component(j)).or..not.ieee_is_finite(trial_small_component(j))) then
                if (present(point)) point = j
                return
            end if
        end do
        if (present(point)) point = 0
        peak = max(maxval(abs(trial_large_component(2:last))),maxval(abs(trial_small_component(2:last))))
        if (peak<=0) return
        shift = trial_scale(peak)
        radial_workspace_a(1) = 0
        if (shift==0) then
            radial_workspace_a(2:last) = (trial_large_component(2:last)**2 + trial_small_component(2:last)**2) &
                *radial_grid_derivative(2:last)
        else
            radial_workspace_a(2:last) = (scale(trial_large_component(2:last),-shift)**2 + &
                scale(trial_small_component(2:last),-shift)**2)*radial_grid_derivative(2:last)
        end if
        integration_last_index = last
        call integrate_radial_grid(squared)
        if (.not.positive_finite(squared)) return
        if (exponent(sqrt(squared))+shift>maxexponent(length)) return
        length = scale(sqrt(squared),shift)
        if (.not.positive_finite(length)) return
        ! Never pass an unrepresentable normalization to the damping path.
        if (length<1) then
            if (max(peak,abs(trial_large_origin_parameter))>huge(length)*length) return
        end if
        failed = .false.
    end subroutine

    subroutine normalize_trial(length)
        real(real64), intent(in) :: length
        real(real64) :: factor
        integer :: last

        last = trial_orbital_last_grid_index
        if (length<tiny(length)) then
            trial_large_origin_parameter = trial_large_origin_parameter/length
            trial_large_component(:last) = trial_large_component(:last)/length
            trial_small_component(:last) = trial_small_component(:last)/length
        else
            factor = 1.0_real64/length
            trial_large_origin_parameter = trial_large_origin_parameter*factor
            trial_large_component(:last) = trial_large_component(:last)*factor
            trial_small_component(:last) = trial_small_component(:last)*factor
        end if
    end subroutine

    subroutine save_trial(saved,orbital,match,nodes,reversals)
        type(saved_trial), intent(out) :: saved
        integer, intent(in) :: orbital,match,nodes,reversals
        saved%last = trial_orbital_last_grid_index
        saved%large(:saved%last) = trial_large_component(:saved%last)
        saved%small(:saved%last) = trial_small_component(:saved%last)
        saved%origin = trial_large_origin_parameter
        saved%small_origin = trial_small_origin_parameter
        saved%match = match
        saved%nodes = nodes
        saved%reversals = reversals
        saved%energy = orbital_energy_parameters(orbital)
    end subroutine

    subroutine restore_trial(saved,orbital,match,nodes,reversals)
        type(saved_trial), intent(in) :: saved
        integer, intent(in) :: orbital
        integer, intent(out) :: match,nodes,reversals
        trial_orbital_last_grid_index = saved%last
        trial_large_component(:saved%last) = saved%large(:saved%last)
        trial_small_component(:saved%last) = saved%small(:saved%last)
        trial_large_component(saved%last+1:) = 0.0_real64
        trial_small_component(saved%last+1:) = 0.0_real64
        trial_large_origin_parameter = saved%origin
        trial_small_origin_parameter = saved%small_origin
        match = saved%match
        nodes = saved%nodes
        reversals = saved%reversals
        orbital_energy_parameters(orbital) = saved%energy
        integration_last_index = saved%last
    end subroutine

    subroutine attempt(orbital,reversals,match,nodes,report,value,problem)
        use solve_radial_orbital_interface, only: solve_radial_orbital
        integer, intent(in) :: orbital
        integer, intent(inout) :: reversals
        integer, intent(out) :: match,nodes
        logical, intent(in) :: report
            real(real64), intent(out) :: value
            type(radial_issue), intent(out) :: problem
            logical :: bad

            value = 0
            call solve_radial_orbital(orbital,bad,reversals,match,nodes,report,problem)
            if (.not.bad) then
                call trial_norm(value,bad,problem%point)
                if (bad) then
                    problem%stage = "trial_norm"
                else if (.not.positive_finite(orbital_energy_parameters(orbital))) then
                    problem%stage = "trial_energy"
                else if (radial_solution_methods(orbital)==4) then
                    if (abs(value-1)>sqrt(epsilon(value))) problem%stage = "variation_norm"
                end if
            else if (problem%stage=="") then
                problem%stage = "radial_solve"
            end if
            if (problem%stage/="") then
                problem%orbital = orbital
                if (problem%reason=="") problem%reason = "invalid_trial"
            end if
        end subroutine

    subroutine align_damped_trial(orbital,weight,reversals,report,synchronize)
        use radial_wavefunctions, only: orbitals => current_radial_orbitals
        integer, intent(in) :: orbital
        real(real64), intent(in) :: weight
        integer, intent(inout) :: reversals
        logical, intent(in) :: report
        procedure(guard_decision), optional :: synchronize
        integer :: last
        logical :: flip
        real(real64) :: overlap, predicted_norm_squared

        if (.not.guarded_radial_updates .or. .not.is_correlation_orbital(orbital)) return
        if (radial_solution_methods(orbital) < 3) return
        last = min(trial_orbital_last_grid_index,orbitals%last_grid_index(orbital))
        integration_last_index = last
        radial_workspace_a(1) = 0.0_real64
        radial_workspace_a(2:last) = radial_grid_derivative(2:last)*( &
            orbitals%large_components(2:last,orbital)*trial_large_component(2:last) + &
            orbitals%small_components(2:last,orbital)*trial_small_component(2:last))
        call integrate_radial_grid(overlap)
        ! For normalized columns, avoid cancellation that would amplify
        ! the mixed spinor by more than a factor of two.
        predicted_norm_squared = weight**2+(1-weight)**2+2*weight*(1-weight)*overlap
        flip = overlap < 0.0_real64 .and. predicted_norm_squared < 0.25_real64
        if (present(synchronize)) call synchronize(flip)
        if (.not.flip) return
        last = trial_orbital_last_grid_index
        trial_large_origin_parameter = -trial_large_origin_parameter
        trial_small_origin_parameter = -trial_small_origin_parameter
        trial_large_component(:last) = -trial_large_component(:last)
        trial_small_component(:last) = -trial_small_component(:last)
        reversals = reversals+1
        if (report) write(output_unit,'(a,i0)') "SCF radial guard aligned orbital=",orbital
    end subroutine align_damped_trial
end module radial_trial_state
