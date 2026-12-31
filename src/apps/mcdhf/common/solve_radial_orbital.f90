module solve_radial_orbital_interface
    use iso_fortran_env, only: real64
    use radial_status, only: radial_issue
    use radial_trial_steps
    use scf_iteration_state, only: radial_solution_methods
    use orbital_csf_basis, only: orbital_energy_parameters
    use radial_dirac_workspace, only: trial_large_component,trial_small_component,trial_orbital_last_grid_index
    use solve_radial_eigenvalue_interface, only: solve_radial_eigenvalue
    use integrate_radial_inward_interface, only: integrate_radial_inward
    implicit none (type,external)
    private
    public :: solve_radial_orbital, choose_variation_step, normalization_step
contains

    ! Follow step 2 of C. Froese Fischer, Comput. Phys. Rep. 3 (1986), Algorithms 5.2 and 5.3.
    ! Match inward and outward spinors at matching_grid_index. Methods 1 and 2 also iterate the trial energy.
    subroutine solve_radial_orbital(orbital_index, solve_failed, orbital_sign_reversal_count, matching_grid_index, &
        & radial_node_count, report_energy_reset, issue)
        integer, intent(in) :: orbital_index
        integer, intent(inout) :: orbital_sign_reversal_count
        integer, intent(out) :: matching_grid_index
        integer, intent(out) :: radial_node_count
        logical, intent(out) :: solve_failed
        logical, intent(in) :: report_energy_reset
        type(radial_issue), intent(out) :: issue
        type(radial_trial) :: trial

        trial%k=orbital_index
        trial%reversals=orbital_sign_reversal_count
        call prepare_trial(trial)
        orbital_energy_parameters(orbital_index)=solve_radial_eigenvalue(orbital_index)
        call bound_energy(trial,report_energy_reset)
        do while (.not.trial%failed.and..not.trial%analytic)
            call select_match(trial)
            if (trial%failed) exit
            call propagate_homogeneous(trial)
            if (trial%failed) exit
            if (.not.trial%paired) then
                trial%issue%stage = "homogeneous_inward"
                call integrate_radial_inward (trial%k, trial%match, trial%pair%hp, trial%pair%hq, &
                    & trial%h_last,trial%failed,trial%issue)
                if (trial%failed) exit
            end if
            call propagate_source(trial)
            if (trial%failed) exit
            if (trial%paired) then
                call integrate_radial_inward(trial%k,trial%match,trial_large_component,trial_small_component, &
                    trial%s_last,trial%failed,trial%issue,trial%pair)
                trial%h_last = trial%s_last
            else
                trial%issue%stage = "sourced_inward"
                call integrate_radial_inward (trial%k, trial%match, trial_large_component, trial_small_component, &
                    trial%s_last,trial%failed,trial%issue)
            end if
            if (trial%failed) exit
            call match_columns(trial)
            if (trial%failed) exit
            call combine_columns(trial)
            if (radial_solution_methods(orbital_index)==2.or.radial_solution_methods(orbital_index)==4) then
                call variation_source(trial)
                if (trial%failed) exit
                trial%issue%stage = "variation_inward"
                call integrate_radial_inward (trial%k, trial%match, trial%vp, &
                    trial%vq, trial%v_last,trial%failed,trial%issue)
                if (trial%failed) exit
                call variation_step(trial)
                if (trial%failed) exit
                call update_variation(trial)
            else
                trial_orbital_last_grid_index=trial%last
            end if
            call check_spinor(trial)
            if (trial%failed) exit
            call count_nodes(trial)
            call update_energy(trial)
            if (.not.trial%failed) exit
            ! Methods 1 and 2 request another trial when the energy is updated.
            trial%failed=.false.
        end do
        matching_grid_index=trial%match
        radial_node_count=trial%nodes
        orbital_sign_reversal_count=trial%reversals
        solve_failed=trial%failed
        issue=trial%issue
    end subroutine solve_radial_orbital
end module solve_radial_orbital_interface
