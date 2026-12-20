! Optional method-4 retry on an unchanged potential, before SC_error or damping history is updated.
module radial_trial_control
    use, intrinsic :: iso_fortran_env, only: real64, output_unit
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use radial_dirac_workspace, only: trial_large_component, trial_small_component, trial_orbital_last_grid_index, &
        trial_large_origin_parameter, trial_small_origin_parameter
    use scf_iteration_state, only: radial_update_history, radial_history, radial_solution_methods
    use radial_quadrature_workspace, only: radial_workspace_a, integration_last_index
    use radial_grid_state, only: radial_grid_derivative, radial_point_count
    use radial_quadrature, only: integrate_radial_grid
    use scf_policy, only: guarded_radial_updates, detailed_scf
    use correlation_orbital_flags, only: is_correlation_orbital
    implicit none (type, external)
    private
    public :: trial_norm, solve_scf_trial, record_radial_risk, align_damped_trial, guard_decision

    abstract interface
        subroutine guard_decision(flag, root_only)
            implicit none (type, external)
            logical, intent(inout) :: flag
            logical, intent(in) :: root_only
        end subroutine
    end interface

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
        do i=first,last
            amplitude = amplitude + sum(weights*trial_large_component(i-4:i+4))**2 &
                + sum(weights*trial_small_component(i-4:i+4))**2
        end do
        amplitude = sqrt(amplitude/(last-first+1))/norm
    end function interior_oscillation

    subroutine trial_norm(norm_squared, failed)
        real(real64), intent(out) :: norm_squared
        logical, intent(out) :: failed
        integer :: last

        failed = .true.
        norm_squared = 0.0_real64
        last = trial_orbital_last_grid_index
        if (last < 3 .or. last > radial_point_count) return
        if (.not.ieee_is_finite(trial_large_origin_parameter)) return
        if (.not.all(ieee_is_finite(trial_large_component(:last)))) return
        if (.not.all(ieee_is_finite(trial_small_component(:last)))) return
        radial_workspace_a(1) = 0.0_real64
        radial_workspace_a(2:last) = (trial_large_component(2:last)**2 + trial_small_component(2:last)**2) &
            *radial_grid_derivative(2:last)
        integration_last_index = last
        call integrate_radial_grid(norm_squared)
        if (.not.ieee_is_finite(norm_squared)) return
        failed = norm_squared <= tiny(norm_squared)
    end subroutine trial_norm

    subroutine solve_scf_trial(orbital, failed, reversals, match, nodes, report, norm_squared, synchronize)
        use grasp_parameters, only: max_radial_points
        use orbital_csf_basis, only: orbital_energy_parameters
        use solve_radial_orbital_interface, only: solve_radial_orbital
        integer, intent(in) :: orbital
        integer, intent(inout) :: reversals
        integer, intent(out) :: match, nodes
        logical, intent(in) :: report
        logical, intent(out) :: failed
        real(real64), intent(out) :: norm_squared
        procedure(guard_decision), optional :: synchronize
        integer :: method, last, saved_match, saved_nodes, saved_reversals
        real(real64) :: old_energy, energy, origin, small_origin, norm, candidate_norm_squared
        real(real64) :: large(max_radial_points), small(max_radial_points)
        logical :: retry, rejected

        method = radial_solution_methods(orbital)
        old_energy = orbital_energy_parameters(orbital)
        call solve_radial_orbital(orbital, failed, reversals, match, nodes, report)
        if (.not.failed) call trial_norm(norm_squared,failed)
        if (.not.failed) failed = .not.ieee_is_finite(orbital_energy_parameters(orbital))
        if (method == 4 .and. .not.failed) failed = abs(sqrt(norm_squared)-1.0_real64) > sqrt(epsilon(norm_squared))
        if (present(synchronize) .and. guarded_radial_updates .and. method >= 3) call synchronize(failed,.false.)
        if (failed .or. .not.guarded_radial_updates .or. method /= 3) return
        if (.not.is_correlation_orbital(orbital)) return

        norm = sqrt(norm_squared)
        call record_radial_risk(radial_history(orbital),norm,interior_oscillation(match,norm),retry)
        if (present(synchronize)) call synchronize(retry,.true.)
        if (.not.retry) return
        if (report.and.detailed_scf) write(output_unit,'(a,i0,a,es25.17e3)') &
            "SCF guard method=3 index=",orbital," norm=",norm

        ! Neither candidate has yet been committed to the orbital set.
        last = trial_orbital_last_grid_index
        large(:last) = trial_large_component(:last)
        small(:last) = trial_small_component(:last)
        origin = trial_large_origin_parameter
        small_origin = trial_small_origin_parameter
        saved_match = match
        saved_nodes = nodes
        saved_reversals = reversals
        energy = orbital_energy_parameters(orbital)
        orbital_energy_parameters(orbital) = old_energy
        radial_solution_methods(orbital) = 4
        reversals = 0
        call solve_radial_orbital(orbital,rejected,reversals,match,nodes,report)
        radial_solution_methods(orbital) = method
        if (.not.rejected) rejected = .not.ieee_is_finite(orbital_energy_parameters(orbital))
        if (.not.rejected) call trial_norm(candidate_norm_squared,rejected)
        if (.not.rejected.and.report.and.detailed_scf) write(output_unit,'(a,i0,a,es25.17e3)') &
            "SCF guard method=4 index=",orbital," norm=",sqrt(candidate_norm_squared)
        if (.not.rejected) rejected = abs(sqrt(candidate_norm_squared)-1.0_real64) > sqrt(epsilon(norm))
        if (present(synchronize)) call synchronize(rejected,.false.)
        if (rejected) then
            trial_orbital_last_grid_index = last
            trial_large_component(:last) = large(:last)
            trial_small_component(:last) = small(:last)
            trial_large_component(last+1:) = 0.0_real64
            trial_small_component(last+1:) = 0.0_real64
            trial_large_origin_parameter = origin
            trial_small_origin_parameter = small_origin
            match = saved_match
            nodes = saved_nodes
            reversals = saved_reversals
            orbital_energy_parameters(orbital) = energy
            integration_last_index = last
            if (report) write(output_unit,'(a,i0)') "SCF radial guard rejected method 4 orbital=",orbital
        else
            norm_squared = candidate_norm_squared
            radial_history(orbital)%prefer_variation = .true.
            if (report) write(output_unit,'(a,i0)') "SCF radial guard accepted method 4 orbital=",orbital
        end if
    end subroutine solve_scf_trial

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
        if (present(synchronize)) call synchronize(flip,.true.)
        if (.not.flip) return
        last = trial_orbital_last_grid_index
        trial_large_origin_parameter = -trial_large_origin_parameter
        trial_small_origin_parameter = -trial_small_origin_parameter
        trial_large_component(:last) = -trial_large_component(:last)
        trial_small_component(:last) = -trial_small_component(:last)
        reversals = reversals+1
        if (report) write(output_unit,'(a,i0)') "SCF radial guard aligned orbital=",orbital
    end subroutine align_damped_trial
end module radial_trial_control
