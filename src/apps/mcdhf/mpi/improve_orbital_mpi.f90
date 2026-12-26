! Coordinate an orbital update using potentials assembled across MPI ranks.
module improve_orbital_mpi_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: improve_orbital_mpi, merge_direct_coefficients, sync_issue, abort_radial_update
contains

    subroutine improve_orbital_mpi (extended_optimal_level, orbital_index, sort_by_self_consistency, &
        maximum_orbital_damping,trace,control)
        ! Module dependencies
        use scf_iteration_output, only: write_orbital_update
        use scf_report, only: report_trial_failure, report_radial_issue, report_failure
        use radial_status, only: radial_issue
        use, intrinsic :: iso_fortran_env, only: real64, error_unit
        use rmcdhf_mcp_io, only: mcp_now, profile_stage
        use scf_policy, only: detailed_scf,correlation_phase
        use mpi_radial_status, only: check_phase_codes
        use scf_damping_control, only: damping_control
        use scf_diagnostics, only: sweep_trace
        use scf_iteration_state, only: orbital_updates_per_scf_iteration
        use radial_grid_state, only: radial_point_count
        use mpi_state, only: mpi_rank
        use orbital_csf_basis, only: orbital_count, orbital_energy_parameters
        use scf_orthogonality_control, only: enforce_orbital_orthogonality
        use scf_iteration_state, only: radial_solution_methods

        ! Procedure interfaces
        use build_orbital_potential_mpi_interface, only: build_orbital_potential_mpi
        use calculate_deferred_corrections_interface, only: calculate_deferred_corrections
        use radial_trial_control, only: solve_scf_trial, align_damped_trial, normalize_trial

        ! Module dependencies
        use radial_orbital_orthogonalization, only: orthogonalize_radial_orbitals

        !  Procedure interfaces
        use calculate_lagrange_multipliers_mpi_interface, only: calculate_lagrange_multipliers_mpi

        ! Procedure interfaces
        use evaluate_radial_self_consistency_interface, only: evaluate_radial_self_consistency
        use damp_orbital_update_interface, only: damp_orbital_update
        use orthogonalize_same_kappa_orbitals_interface, only: orthogonalize_same_kappa_orbitals
        implicit none (type, external)

        ! Arguments
        type(sweep_trace), intent(inout) :: trace
        type(damping_control), intent(inout) :: control
        integer, intent(in) :: orbital_index
        real(real64), intent(inout) :: maximum_orbital_damping
        logical, intent(in) :: extended_optimal_level
        logical :: sort_by_self_consistency

        ! Local constants
        real(real64), parameter :: method_switch_norm_error_threshold = 2.0e-1_real64
        real(real64), parameter :: method_switch_energy_change_threshold = 5.0e-3_real64
        real(real64), parameter :: iteration_reduction_energy_threshold = 1.0e-4_real64

        ! Local declarations
        integer :: potential_grid_point_count, orbital_sign_reversal_count, matching_grid_index, &
            & radial_node_count, orthogonalization_orbital_count
        real(real64) :: attempt_started
        real(real64) :: old_orbital_energy, radial_norm, &
            normalization_factor, relative_energy_change, normalization_error, orbital_damping_factor
        integer :: phase_codes(orbital_count)
        logical :: solve_failed, recording, evaluated
        type(radial_issue) :: issue
        recording = detailed_scf .and. mpi_rank==0
        if (recording) then
            call trace%begin_update(orbital_index)
        else
            trace%update = trace%update+1
        end if
        do
            if (recording) trace%attempt = trace%attempt+1
            attempt_started = mcp_now()
            old_orbital_energy = orbital_energy_parameters(orbital_index)
            ! Assemble the direct, exchange, and constraint terms for the radial equation.
            potential_grid_point_count = radial_point_count
            call build_orbital_potential_mpi (extended_optimal_level, orbital_index, potential_grid_point_count)
            ! Calculate deferred corrections
            call calculate_deferred_corrections (orbital_index)
            orbital_sign_reversal_count = 0
            call merge_direct_coefficients(orbital_index,recording)
            call solve_scf_trial(orbital_index,solve_failed,orbital_sign_reversal_count,matching_grid_index, &
                radial_node_count,mpi_rank == 0,radial_norm,issue,sync_radial_decision,sync_issue)
            ! Upon failure issue message; take corrective action if possible
            if (solve_failed) then
                if (mpi_rank==0) call report_radial_issue(issue,trace%iteration,trace%update)
                if (mpi_rank==0) control%exclude_cycle = .true.
                if (recording.and.mpi_rank==0) write(*,'(4(a,i0))') "SCF failed iter=",trace%iteration," update=",trace%update, &
                    " attempt=",trace%attempt," index=",orbital_index
                if (mpi_rank==0) call report_trial_failure(orbital_index,radial_solution_methods(orbital_index))
                if (radial_solution_methods(orbital_index) >= 3) then
                    call abort_radial_update()
                end if
                if (radial_solution_methods(orbital_index) /= 2) then
                    call profile_stage("radial_failure_retry",orbital_index,0,attempt_started)
                    radial_solution_methods(orbital_index) = 2
                    call orthogonalize_radial_orbitals
                    call calculate_lagrange_multipliers_mpi (extended_optimal_level)
                    cycle
                else
                    if (mpi_rank == 0) write (error_unit, '(/,/," ****** Error in SUBROUTINE improve_orbital_mpi ******"/,&
                        &" Convergence not obtained"/)')
                    call abort_radial_update()
                end if
            end if
            ! Measure the orbital change using the square root of its occupation as a weight.

            call evaluate_radial_self_consistency (orbital_index)
            if (recording) call trace%raw_trial(orbital_index,radial_norm,matching_grid_index)
            call normalize_trial(radial_norm)
            ! Check if different method should be used or if improvement
            ! count should be reduced
            relative_energy_change = abs(1.0_real64 - old_orbital_energy/orbital_energy_parameters(orbital_index))
            if (radial_solution_methods(orbital_index) == 1) then
                normalization_factor = 1.0_real64/max(radial_norm,tiny(radial_norm))
                normalization_error = max(abs(1.0_real64 - radial_norm),abs(normalization_factor - 1.0_real64))
                if (relative_energy_change<method_switch_energy_change_threshold .and. &
                    & normalization_error>method_switch_norm_error_threshold) then
                    radial_solution_methods(orbital_index) = 2
                    cycle
                end if
            else
                if (relative_energy_change<iteration_reduction_energy_threshold .and. orbital_updates_per_scf_iteration>1) &
                    orbital_updates_per_scf_iteration = orbital_updates_per_scf_iteration - 1
            end if
            exit
        end do
        call control%choose_weight(orbital_index,radial_norm,old_orbital_energy, &
            orbital_damping_factor,evaluated)
        if (recording) call trace%trial(orbital_index,radial_norm,orbital_damping_factor, &
            old_orbital_energy,evaluated)
        call align_damped_trial(orbital_index,orbital_damping_factor,orbital_sign_reversal_count, &
            mpi_rank == 0,sync_radial_decision)
        call damp_orbital_update(orbital_index,orbital_sign_reversal_count,orbital_damping_factor,issue,recording)
        if (recording.and.issue%stage=="") call trace%stage(orbital_index,"damped")
        if (issue%stage=="".and.enforce_orbital_orthogonality) then
            orthogonalization_orbital_count = orbital_count
            call orthogonalize_same_kappa_orbitals(orthogonalization_orbital_count,orbital_index, &
                sort_by_self_consistency,issue,recording,trace%before_update,phase_codes)
        end if
        call sync_issue(issue)
        if (correlation_phase=="overlap".and.issue%stage=="") call check_phase_codes(phase_codes,issue)
        if (issue%stage/="") then
            if (mpi_rank==0) call report_radial_issue(issue,trace%iteration,trace%update)
            if (mpi_rank==0) call report_failure("Invalid accepted orbital")
            call abort_radial_update()
        end if
        if (recording.and.enforce_orbital_orthogonality) call trace%stage(orbital_index,"orthogonalized")
        if (mpi_rank == 0) call write_orbital_update(orbital_index, radial_norm-1, &
            orbital_damping_factor, matching_grid_index)
        maximum_orbital_damping = max(maximum_orbital_damping,abs(orbital_damping_factor))

        return
    end subroutine improve_orbital_mpi

    ! The origin expansion uses the same rank-ordered direct terms in
    ! production and in a frozen-state trial.
    subroutine merge_direct_coefficients(orbital_index,recording)
        use iso_fortran_env, only: real64
        use rmcdhf_mcp_io, only: mcp_now,profile_stage
        use mpi_origin_partners, only: gather_origin_partners
        use scf_iteration_state, only: direct_orbital_indices, direct_coefficients, direct_coefficient_count, &
            direct_coefficient_capacity
        use mpi_state, only: mpi_process_count
        integer, intent(in) :: orbital_index
        logical, intent(in) :: recording
        real(real64) :: reduction_started

        if (mpi_process_count==1) return
        reduction_started = mcp_now()
        call gather_origin_partners(orbital_index, recording, direct_orbital_indices, direct_coefficients, &
            direct_coefficient_count, direct_coefficient_capacity)
        call profile_stage("direct_coefficient_reduction",orbital_index,0,reduction_started)
    end subroutine

    subroutine sync_issue(issue)
        use iso_fortran_env, only: real64
        use radial_status, only: radial_issue
        use mpi_radial_status, only: agree_radial_issue
        use rmcdhf_mcp_io, only: mcp_now,profile_stage
        type(radial_issue), intent(inout) :: issue
        real(real64) :: started

        started = mcp_now()
        call agree_radial_issue(issue)
        call profile_stage("radial_failure_sync",issue%orbital,0,started)
    end subroutine

    subroutine sync_radial_decision(flag)
        use mpi_state, only: mpi_bcast, mpi_comm_world, mpi_logical, mpi_success
        use mpi_io_errors, only: abort_input_mpi
        logical, intent(inout) :: flag
        integer :: status

        call mpi_bcast(flag,1,mpi_logical,0,mpi_comm_world,status)
        if (status/=mpi_success) call abort_input_mpi()
    end subroutine

    ! Only reached after a collective failure decision. Let rank zero flush
    ! the selected diagnostic before another rank shuts down the communicator.
    subroutine abort_radial_update()
        use mpi_state, only: mpi_barrier, mpi_comm_world
        use mpi_io_errors, only: abort_input_mpi
        integer :: status
        call mpi_barrier(mpi_comm_world,status)
        call abort_input_mpi()
        error stop "Radial update failed"
    end subroutine
end module improve_orbital_mpi_interface
