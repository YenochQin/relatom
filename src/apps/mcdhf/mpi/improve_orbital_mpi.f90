module improve_orbital_mpi_interface
    use iso_fortran_env, only: real64,error_unit
    use scf_iteration_output, only: write_orbital_update
    use scf_report, only: report_trial_failure,report_radial_issue,report_failure
    use radial_status, only: radial_issue
    use scf_damping_control, only: damping_control,weight_decision
    use scf_iteration_state, only: radial_solution_methods
    use orbital_csf_basis, only: orbital_count,orbital_energy_parameters
    use scf_orthogonality_control, only: enforce_orbital_orthogonality
    use calculate_deferred_corrections_interface, only: calculate_deferred_corrections
    use radial_trial_control, only: solve_scf_trial,align_damped_trial
    use radial_orbital_orthogonalization, only: orthogonalize_radial_orbitals
    use evaluate_radial_self_consistency_interface, only: evaluate_radial_self_consistency
    use damp_orbital_update_interface, only: damp_orbital_update
    use orthogonalize_same_kappa_orbitals_interface, only: orthogonalize_same_kappa_orbitals
    use orbital_trial_selection, only: change_method
    use build_orbital_potential_mpi_interface, only: build_orbital_potential_mpi
    use calculate_lagrange_multipliers_mpi_interface, only: calculate_lagrange_multipliers_mpi
    use radial_grid_state, only: radial_point_count
    use mpi_state, only: mpi_rank
    use mpi_radial_status, only: check_phase_codes
    use scf_policy, only: correlation_phase
    implicit none (type, external)
    private
    public :: improve_orbital_mpi, sync_issue, abort_radial_update
contains
    subroutine improve_orbital_mpi(eol,k,sort_by_error,iteration,update,control)
        logical :: eol,sort_by_error
        integer, intent(in) :: k
        type(damping_control), intent(inout) :: control
        type(weight_decision) :: decision
        type(radial_issue) :: issue
        integer :: reversals,match,nodes
        real(real64) :: old_energy,norm
        logical :: failed
        integer :: phases(orbital_count)
        integer, intent(in) :: iteration
        integer, intent(inout) :: update

        update=update+1
        do
            old_energy=orbital_energy_parameters(k)
            call build_orbital_potential_mpi(eol,k,radial_point_count)
            call calculate_deferred_corrections(k)
            reversals=0
            phases=0
            call merge_direct_coefficients()
            call solve_scf_trial(k,failed,reversals,match,nodes,mpi_rank==0,norm,issue,sync_radial_decision,sync_issue)
            if (failed) then
                if (mpi_rank==0) call report_radial_issue(issue,iteration,update)
                if (mpi_rank==0) call report_trial_failure(k,radial_solution_methods(k))
                if (radial_solution_methods(k)>=3) then
                    call abort_radial_update()
                end if
                if (radial_solution_methods(k)==2) then
                    if (mpi_rank==0) write(error_unit,"(a)") "Convergence not obtained"
                    call abort_radial_update()
                end if
                radial_solution_methods(k)=2
                call orthogonalize_radial_orbitals()
                call calculate_lagrange_multipliers_mpi(eol)
                cycle
            end if
            call evaluate_radial_self_consistency(k)
            if (.not.change_method(k,old_energy,norm)) exit
        end do
        decision=control%decide_weight(k,norm,old_energy)
        call align_damped_trial(k,decision%weight,reversals,mpi_rank==0,sync_radial_decision)
        call damp_orbital_update(k,reversals,decision%weight,issue)
        if (issue%stage=="".and.enforce_orbital_orthogonality) &
            call orthogonalize_same_kappa_orbitals(orbital_count,k,sort_by_error,issue,phases)
        call sync_issue(issue)
        if (correlation_phase=="overlap".and.issue%stage=="") call check_phase_codes(phases,issue)
        if (issue%stage/="") then
            if (mpi_rank==0) call report_radial_issue(issue,iteration,update)
            if (mpi_rank==0) call report_failure("Invalid accepted orbital")
            call abort_radial_update()
        end if
        if (mpi_rank==0) call write_orbital_update(k,norm-1,decision%weight,match)
    end subroutine

    ! The origin expansion uses the same rank-ordered direct terms in
    ! production and in a frozen-state trial.
    subroutine merge_direct_coefficients()
        use mpi_origin_partners, only: gather_origin_partners
        use scf_iteration_state, only: direct_orbital_indices, direct_coefficients, direct_coefficient_count, &
            direct_coefficient_capacity
        use mpi_state, only: mpi_process_count

        if (mpi_process_count==1) return
        call gather_origin_partners(direct_orbital_indices, direct_coefficients, &
            direct_coefficient_count, direct_coefficient_capacity)
    end subroutine

    subroutine sync_issue(issue)
        use radial_status, only: radial_issue
        use mpi_radial_status, only: agree_radial_issue
        type(radial_issue), intent(inout) :: issue

        call agree_radial_issue(issue)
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
    ! the error message before another rank shuts down the communicator.
    subroutine abort_radial_update()
        use mpi_state, only: mpi_barrier, mpi_comm_world
        use mpi_io_errors, only: abort_input_mpi
        integer :: status
        call mpi_barrier(mpi_comm_world,status)
        call abort_input_mpi()
        error stop "Radial update failed"
    end subroutine
end module improve_orbital_mpi_interface
