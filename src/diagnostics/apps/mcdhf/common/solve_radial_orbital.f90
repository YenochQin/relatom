module solve_radial_orbital_interface
    use iso_fortran_env, only: real64
    use radial_status, only: radial_issue
    use radial_trial_steps
    use scf_iteration_state, only: radial_solution_methods
    use orbital_csf_basis, only: orbital_energy_parameters
    use radial_dirac_workspace, only: trial_large_component,trial_small_component,trial_orbital_last_grid_index
    use solve_radial_eigenvalue_interface, only: solve_radial_eigenvalue
    use integrate_radial_inward_interface, only: integrate_radial_inward
    use iso_fortran_env, only: output_unit
    use scf_detail, only: detailed_scf
    use scf_iteration_state, only: orbital_occupation_weights,lower_trial_energy_bound,upper_trial_energy_bound, &
        initial_lower_trial_energy_bound
    use orbital_csf_basis, only: orbital_principal_n,orbital_symmetry_labels
    use scf_phase_analysis, only: energy_condition,report_match,report_propagation
    use radial_quadrature_workspace, only: integration_last_index
    use expected_orbital_nodes, only: expected_radial_node_counts
    use debug_output_settings, only: angular_debug_unit,ensure_debug_output,rmcdhf_debug_flags
    use radial_dirac_workspace, only: trial_large_origin_parameter
    use integrate_radial_inward_interface, only: report_combination
    use print_radial_wavefunction_interface, only: print_radial_wavefunction
    implicit none (type,external)
    private
    public :: solve_radial_orbital, choose_variation_step, normalization_step
    type, public :: radial_join
        integer :: iterations = 0, homogeneous_last = 0, sourced_last = 0
        real(real64) :: outward_q = 0, inward_q = 0, factor = 0, homogeneous_jump = 0, sourced_jump = 0
        logical :: reset = .false.
    end type
contains

    ! Follow step 2 of C. Froese Fischer, Comput. Phys. Rep. 3 (1986), Algorithms 5.2 and 5.3.
    ! Match inward and outward spinors at matching_grid_index. Methods 1 and 2 also iterate the trial energy.
    subroutine solve_radial_orbital(orbital_index, solve_failed, orbital_sign_reversal_count, matching_grid_index, &
        & radial_node_count, report_energy_reset, issue, join)
        integer, intent(in) :: orbital_index
        integer, intent(inout) :: orbital_sign_reversal_count
        integer, intent(out) :: matching_grid_index
        integer, intent(out) :: radial_node_count
        logical, intent(out) :: solve_failed
        logical, intent(in) :: report_energy_reset
        type(radial_issue), intent(out) :: issue
        type(radial_join), optional, intent(out) :: join
        logical :: diagnose
        real(real64) :: binding_terms(5),raw_binding
        type(radial_trial) :: trial

        trial%k=orbital_index
        trial%reversals=orbital_sign_reversal_count
        if (rmcdhf_debug_flags(22)) then
            call ensure_debug_output()
            write (angular_debug_unit, '(/,/," Debug printout active; orbital: ",1i2,1a2)') &
                orbital_principal_n(orbital_index), orbital_symmetry_labels(orbital_index)
        end if
        call prepare_trial(trial)
        diagnose = report_energy_reset.and.detailed_scf.and.trial%paired
        raw_binding = solve_radial_eigenvalue(orbital_index,binding_terms)
        orbital_energy_parameters(orbital_index) = raw_binding
        if (diagnose) write(output_unit,'(a,i0,9(a,es25.17e3))') "SCF binding index=",orbital_index, &
            " q=",orbital_occupation_weights(orbital_index)," b1=",binding_terms(1)," b2=",binding_terms(2), &
            " b3=",binding_terms(3)," b4=",binding_terms(4)," b5=",binding_terms(5)," raw=",raw_binding, &
            " initial_lower=",initial_lower_trial_energy_bound," condition=",energy_condition(binding_terms,raw_binding)
        if (raw_binding<lower_trial_energy_bound.and.raw_binding<=0.0_real64) then
            if (report_energy_reset) then
                    if (detailed_scf) write(output_unit,'(2(a,i0),2(a,es25.17e3))') "SCF lower_reset index=", &
                        orbital_index," method=",radial_solution_methods(orbital_index), &
                        " energy=",orbital_energy_parameters(orbital_index)," bound=",lower_trial_energy_bound
            end if
            if (present(join)) join%reset=.true.
        else if (radial_solution_methods(orbital_index)<=2.and.raw_binding>upper_trial_energy_bound &
            .and.raw_binding>trial%ceiling) then
            if (present(join)) join%reset=.true.
        end if
        call bound_energy(trial,report_energy_reset)
        do while (.not.trial%failed.and..not.trial%analytic)
            call select_match(trial)
            if (trial%failed) exit
            if (diagnose) write(output_unit,'(2(a,i0),2(a,es25.17e3))') "SCF turning index=",trial%k, &
                " match=",trial%match," binding=",orbital_energy_parameters(trial%k), &
                " lower=",lower_trial_energy_bound
            call propagate_homogeneous(trial)
            if (trial%failed) exit
            if (diagnose) call report_propagation(trial%k,trial%match)
            if (.not.trial%paired) then
                trial%issue%stage = "homogeneous_inward"
                call integrate_radial_inward (trial%k, trial%match, trial%pair%hp, trial%pair%hq, &
                    & trial%h_last,trial%failed,trial%issue, &
                    report_energy_reset.and.detailed_scf)
                if (trial%failed) exit
            end if
            call propagate_source(trial)
            if (trial%failed) exit
            if (trial%paired) then
                call integrate_radial_inward(trial%k,trial%match,trial_large_component,trial_small_component, &
                    trial%s_last,trial%failed,trial%issue,diagnose,trial%pair)
                trial%h_last = trial%s_last
            else
                trial%issue%stage = "sourced_inward"
                call integrate_radial_inward (trial%k, trial%match, trial_large_component, trial_small_component, &
                    trial%s_last,trial%failed,trial%issue, &
                    report_energy_reset.and.detailed_scf)
            end if
            if (trial%failed) exit
            call match_columns(trial)
            if (trial%failed) exit
            if (present(join)) then
                join%iterations = trial%iteration
                join%homogeneous_last = trial%h_last
                join%sourced_last = trial%s_last
                join%factor = trial%factor
                join%homogeneous_jump = trial%jump
                join%sourced_jump = trial%s_in-trial%s_out
                join%outward_q = trial%s_out+trial%factor*trial%h_out
                join%inward_q = trial%s_in+trial%factor*trial%h_in
            end if
            if (diagnose) call report_match(trial%k,trial%match, &
                [trial%h_last,trial%s_last], &
                [trial%h_out,trial%h_in], &
                [trial%s_out,trial%s_in],trial%factor, &
                trial%pair%hp(:trial%last),trial%pair%hq(:trial%last), &
                trial_large_component(:trial%last),trial_small_component(:trial%last))
            call combine_columns(trial)
            if (radial_solution_methods(orbital_index)==2.or.radial_solution_methods(orbital_index)==4) then
                call variation_source(trial)
                if (trial%failed) exit
                trial%issue%stage = "variation_inward"
                call integrate_radial_inward (trial%k, trial%match, trial%vp, &
                    trial%vq, trial%v_last,trial%failed,trial%issue, &
                    report_energy_reset.and.detailed_scf)
                if (trial%failed) exit
                call variation_step(trial)
                if (trial%failed) exit
                if (present(join)) then
                    join%outward_q = join%outward_q+trial%step*(trial%v_out+ &
                        trial%factor*trial%h_out)
                    join%inward_q = join%inward_q+trial%step*(trial%v_in+ &
                        trial%factor*trial%h_in)
                end if
                call update_variation(trial)
            else
                trial_orbital_last_grid_index=trial%last
            end if
            call check_spinor(trial)
            if (trial%failed) exit
            if (diagnose) call report_combination(trial%k,trial%match,trial%last, &
                trial_large_component,trial_small_component,trial%factor,trial%pair)
            if (rmcdhf_debug_flags(23)) call print_radial_wavefunction (trial%k)
            call count_nodes(trial)
            if (rmcdhf_debug_flags(22)) then
                call ensure_debug_output()
                write (angular_debug_unit, '(" Iteration number: ",1i2,", limit: ",1i2,/, &
                    &" trial_large_origin_parameter = ",1es21.13e3,/&
                    &," orbital_energy_parameters = ",1es21.13e3,", energy_correction = ",1es21.13e3,/, &
                    &" Lower bound on energy: ",1es21.13e3,&
                    &", upper bound: ",1es21.13e3,/," Join point: ",1i4,", Maximum tabulation point:",1i4,/,&
                    &" Number of nodes counted: ",1i2,", Correct number: ",1i2,/," Sign of P at first oscillation: ",f3.0)') &
                    trial%iteration, trial%limit, trial_large_origin_parameter, &
                        orbital_energy_parameters(trial%k), &
                        & trial%correction, lower_trial_energy_bound, &
                    upper_trial_energy_bound, trial%match, integration_last_index, trial%nodes, &
                        expected_radial_node_counts(trial%k), &
                        & trial%first_sign
            end if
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
