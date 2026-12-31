module improve_orbital_interface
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
    use build_orbital_potential_interface, only: build_orbital_potential
    use calculate_lagrange_multipliers_interface, only: calculate_lagrange_multipliers
    use radial_grid_state, only: radial_point_count
    use scf_detail, only: detailed_scf
    use scf_diagnostics, only: sweep_trace
    implicit none (type, external)
    private
    public :: improve_orbital
contains
    subroutine improve_orbital(eol,k,sort_by_error,trace,control)
        logical :: eol,sort_by_error
        integer, intent(in) :: k
        type(damping_control), intent(inout) :: control
        type(weight_decision) :: decision
        type(radial_issue) :: issue
        integer :: reversals,match,nodes
        real(real64) :: old_energy,norm
        logical :: failed
        integer, parameter :: mpi_rank=0
        type(sweep_trace), intent(inout) :: trace
        logical :: recording

        recording=detailed_scf.and.mpi_rank==0
        if (recording) then
            call trace%begin_update(k)
        else
            trace%update=trace%update+1
        end if
        do
            if (recording) trace%attempt=trace%attempt+1
            old_energy=orbital_energy_parameters(k)
            call build_orbital_potential(eol,k,radial_point_count)
            call calculate_deferred_corrections(k)
            reversals=0
            call solve_scf_trial(k,failed,reversals,match,nodes,mpi_rank==0,norm,issue)
            if (failed) then
                if (mpi_rank==0) call report_radial_issue(issue,trace%iteration,trace%update)
                if (mpi_rank==0) control%exclude_cycle=.true.
                if (recording) write(*,'(4(a,i0))') "SCF failed iter=",trace%iteration," update=",trace%update, &
                    " attempt=",trace%attempt," index=",k
                if (mpi_rank==0) call report_trial_failure(k,radial_solution_methods(k))
                if (radial_solution_methods(k)>=3) then
                    error stop "Invalid correlation orbital trial"
                end if
                if (radial_solution_methods(k)==2) then
                    if (mpi_rank==0) write(error_unit,"(a)") "Convergence not obtained"
                    error stop
                end if
                radial_solution_methods(k)=2
                call orthogonalize_radial_orbitals()
                call calculate_lagrange_multipliers(eol)
                cycle
            end if
            call evaluate_radial_self_consistency(k)
            if (recording) call trace%raw_trial(k,norm,match)
            if (.not.change_method(k,old_energy,norm)) exit
        end do
        decision=control%decide_weight(k,norm,old_energy)
        if (recording) call trace%trial(k,norm,decision%weight,old_energy,decision%evaluated)
        call align_damped_trial(k,decision%weight,reversals,mpi_rank==0)
        call damp_orbital_update(k,reversals,decision%weight,issue,recording)
        if (recording.and.issue%stage=="") call trace%stage(k,"damped")
        if (issue%stage=="".and.enforce_orbital_orthogonality) &
            call orthogonalize_same_kappa_orbitals(orbital_count,k,sort_by_error,issue,recording,trace%before_update)
        if (issue%stage/="") then
            if (mpi_rank==0) call report_radial_issue(issue,trace%iteration,trace%update)
            if (mpi_rank==0) call report_failure("Invalid accepted orbital")
            error stop "Invalid accepted orbital"
        end if
        if (recording.and.enforce_orbital_orthogonality) call trace%stage(k,"orthogonalized")
        if (mpi_rank==0) call write_orbital_update(k,norm-1,decision%weight,match)
    end subroutine
end module improve_orbital_interface
