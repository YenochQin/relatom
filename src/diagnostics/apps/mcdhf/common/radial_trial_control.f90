module radial_trial_control
    use iso_fortran_env, only: real64, output_unit
    use radial_trial_state
    use scf_iteration_state, only: radial_history, radial_solution_methods
    use radial_status, only: radial_issue
    use correlation_orbital_flags, only: is_correlation_orbital
    use scf_policy, only: guarded_radial_updates
    use scf_detail, only: detailed_scf
    implicit none (type, external)
    private
    public :: trial_norm, normalize_trial, trial_scale, solve_scf_trial, record_radial_risk, align_damped_trial, guard_decision
contains
    subroutine solve_scf_trial(orbital,failed,reversals,match,nodes,report,length,issue,synchronize,agree_failure)
        use orbital_csf_basis, only: orbital_energy_parameters
        integer, intent(in) :: orbital
        integer, intent(inout) :: reversals
        integer, intent(out) :: match, nodes
        logical, intent(in) :: report
        logical, intent(out) :: failed
        real(real64), intent(out) :: length
        type(radial_issue), intent(out) :: issue
        procedure(failure_sync), optional :: agree_failure
        procedure(guard_decision), optional :: synchronize
        integer :: method
        real(real64) :: old_energy,candidate_length
        type(saved_trial) :: saved
        type(radial_issue) :: candidate_issue
        logical :: retry, rejected

        method = radial_solution_methods(orbital)
        old_energy = orbital_energy_parameters(orbital)
        call attempt(orbital,reversals,match,nodes,report,length,issue)
        if (present(agree_failure)) call agree_failure(issue)
        failed = issue%stage/=""
        if (failed .or. .not.guarded_radial_updates .or. method /= 3) return
        if (.not.is_correlation_orbital(orbital)) return

        call record_radial_risk(radial_history(orbital),length,interior_oscillation(match,length),retry)
        if (present(synchronize)) call synchronize(retry)
        if (.not.retry) return
        if (report.and.detailed_scf) write(output_unit,'(a,i0,a,es25.17e3)') &
            "SCF guard method=3 index=",orbital," norm=",length
        call save_trial(saved,orbital,match,nodes,reversals)
        orbital_energy_parameters(orbital) = old_energy
        radial_solution_methods(orbital) = 4
        reversals = 0
        call attempt(orbital,reversals,match,nodes,report,candidate_length,candidate_issue)
        if (report.and.detailed_scf.and.(candidate_issue%stage=="" .or. candidate_issue%stage=="variation_norm")) &
            write(output_unit,'(a,i0,a,es25.17e3)') "SCF guard method=4 index=",orbital," norm=",candidate_length
        if (present(agree_failure)) call agree_failure(candidate_issue)
        radial_solution_methods(orbital) = method
        rejected = candidate_issue%stage/=""
        if (rejected) then
            call restore_trial(saved,orbital,match,nodes,reversals)
            if (report) write(output_unit,'(a,i0,4a,2(a,i0))') "SCF radial guard rejected method 4 orbital=",orbital, &
                " stage=",trim(candidate_issue%stage)," reason=",trim(candidate_issue%reason), &
                " rank=",candidate_issue%rank," point=",candidate_issue%point
        else
            length = candidate_length
            radial_history(orbital)%prefer_variation = .true.
            if (report) write(output_unit,'(a,i0)') "SCF radial guard accepted method 4 orbital=",orbital
        end if
    end subroutine solve_scf_trial
end module radial_trial_control
