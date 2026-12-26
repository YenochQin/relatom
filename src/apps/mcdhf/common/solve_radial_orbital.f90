! Solve the current radial equation and return the updated orbital to the SCF iteration.
module solve_radial_orbital_interface
    use iso_fortran_env, only: real64
    ! Module dependencies
    use radial_node_count, only: count_radial_nodes
    implicit none (type, external)

    ! Module interface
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
        ! Module dependencies
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
        use scf_policy, only: detailed_scf
        use scf_phase_analysis, only: energy_condition, report_match, report_propagation
        use scf_iteration_state, only: orbital_occupation_weights
        use radial_status, only: radial_issue, binding_problem, positive_finite
        use debug_output_settings, only: angular_debug_unit, ensure_debug_output
        use, intrinsic :: iso_fortran_env, only: real64, error_unit, output_unit
        use grasp_parameters,    only: max_radial_points
        use debug_output_settings, only: rmcdhf_debug_flags
        use atomic_calculation_state, only: speed_of_light_au
        use scf_iteration_state, only: minimum_radial_solver_iterations
        use radial_grid_state, only: radial_grid_derivative
        use radial_dirac_workspace, only: trial_large_component, trial_small_component, trial_large_origin_parameter, &
            trial_small_origin_parameter, trial_orbital_last_grid_index
        use orbital_inversion_flags, only: suppress_radial_inversion
        use expected_orbital_nodes, only: expected_radial_node_counts
        use orbital_csf_basis, only: orbital_energy_parameters, orbital_kappa, orbital_l, orbital_principal_n, &
            orbital_symmetry_labels
        use scf_iteration_state, only: radial_solution_methods, lower_trial_energy_bound, upper_trial_energy_bound, &
            initial_lower_trial_energy_bound, initial_upper_trial_energy_bound, asymptotic_nuclear_charge
        use radial_quadrature_workspace, only: integration_last_index, radial_workspace_a
        use radial_wavefunctions, only: current_radial_orbitals

        ! Procedure interfaces
        use estimate_orbital_energy_interface, only: estimate_orbital_energy
        use solve_radial_eigenvalue_interface, only: solve_radial_eigenvalue

        ! Module dependencies
        use dirac_coulomb_radial_orbital, only: evaluate_dirac_coulomb_orbital
        use radial_dirac_coefficients, only: calculate_radial_dirac_coefficients

        ! Procedure interfaces
        use clear_radial_inhomogeneous_terms_interface, only: clear_radial_inhomogeneous_terms

        ! Module dependencies
        use radial_origin_solution, only: solve_radial_origin

        ! Procedure interfaces
        use integrate_radial_outward_interface, only: integrate_radial_outward
        use integrate_radial_inward_interface, only: integrate_radial_inward, paired_tail, report_combination
        use build_radial_inhomogeneous_terms_interface, only: build_radial_inhomogeneous_terms, &
            solve_inhomogeneous_origin

        ! Module dependencies
        use radial_quadrature, only: integrate_radial_grid

        ! Procedure interfaces
        use build_variation_source_term_interface, only: build_variation_source_term
        use print_radial_wavefunction_interface, only: print_radial_wavefunction

        ! Procedure interfaces
        use update_trial_orbital_energy_interface, only: update_trial_orbital_energy
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: orbital_index
        integer, intent(inout) :: orbital_sign_reversal_count
        integer, intent(out) :: matching_grid_index
        integer, intent(out) :: radial_node_count
        logical, intent(out) :: solve_failed
        logical, intent(in) :: report_energy_reset
        type(radial_issue), intent(out) :: issue
        type(radial_join), optional, intent(out) :: join

        ! Local declarations
        integer :: solve_iteration, orbital_relativistic_kappa, maximum_solve_iterations, radial_equation_type, &
            & homogeneous_last_grid_index, inhomogeneous_last_grid_index, combined_last_grid_index, &
            & variation_last_grid_index, combined_variation_last_grid_index, &
            node_count_difference, effective_principal_n
        type(paired_tail) :: pair
        real(real64) :: variation_large_component(max_radial_points), variation_small_component(max_radial_points)
        real(real64) :: twocsq, elast, tenej, energy_correction, first_oscillation_sign, homogeneous_outward_match_small, &
            & homogeneous_inward_match_small, inhomogeneous_outward_match_small, &
            inhomogeneous_inward_match_small, dnorm, alfa, p0h, origin_slope_parameter, small_component_origin_coefficient, &
                & outward_small_variation_at_match, inward_small_variation_at_match, trial_variation_overlap, &
                    variation_norm_squared, energy_step, matching_jump
        real(real64) :: binding_terms(5),raw_binding
        logical :: check, step_found, diagnose, paired
        ! Initialization
        check = .not.suppress_radial_inversion(orbital_index)
        solve_failed = .false.
        solve_iteration = 0
        orbital_relativistic_kappa = orbital_kappa(orbital_index)
        twocsq = 2.0_real64*speed_of_light_au*speed_of_light_au
        ! Debug header
        if (rmcdhf_debug_flags(22)) then
            call ensure_debug_output()
            write (angular_debug_unit, '(/,/," Debug printout active; orbital: ",1i2,1a2)') &
                orbital_principal_n(orbital_index), orbital_symmetry_labels(orbital_index)
        end if
        maximum_solve_iterations = max(minimum_radial_solver_iterations,3*orbital_principal_n(orbital_index))
        call estimate_orbital_energy (orbital_index)
        elast = orbital_energy_parameters(orbital_index)
        paired = radial_solution_methods(orbital_index)==3
        diagnose = report_energy_reset.and.detailed_scf.and.paired
        raw_binding = solve_radial_eigenvalue(orbital_index,binding_terms)
        orbital_energy_parameters(orbital_index) = raw_binding
        if (diagnose) write(output_unit,'(a,i0,9(a,es25.17e3))') "SCF binding index=",orbital_index, &
            " q=",orbital_occupation_weights(orbital_index)," b1=",binding_terms(1)," b2=",binding_terms(2), &
            " b3=",binding_terms(3)," b4=",binding_terms(4)," b5=",binding_terms(5)," raw=",raw_binding, &
            " initial_lower=",initial_lower_trial_energy_bound," condition=",energy_condition(binding_terms,raw_binding)
        issue%reason = binding_problem(orbital_energy_parameters(orbital_index), &
            radial_solution_methods(orbital_index),twocsq,.true.)
        if (issue%reason/="") then
            issue%stage = "trial_energy"
            solve_failed = .true.
            return
        end if
        ! Checks on lower bounds
        if (orbital_energy_parameters(orbital_index) < lower_trial_energy_bound) then
            if (orbital_energy_parameters(orbital_index) > 0.0_real64) then
                lower_trial_energy_bound = orbital_energy_parameters(orbital_index)
            else
                if (report_energy_reset) then
                    if (detailed_scf) write(output_unit,'(2(a,i0),2(a,es25.17e3))') "SCF lower_reset index=", &
                        orbital_index," method=",radial_solution_methods(orbital_index), &
                        " energy=",orbital_energy_parameters(orbital_index)," bound=",lower_trial_energy_bound
                    write (error_unit, '("orbital_energy_parameters(",i0,a,")=",es12.4e3,"; reset to lower_trial_energy_bound")') &
                        orbital_principal_n(orbital_index), trim(orbital_symmetry_labels(orbital_index)), &
                        orbital_energy_parameters(orbital_index)
                end if
                if (present(join)) join%reset = .true.
                orbital_energy_parameters(orbital_index) = lower_trial_energy_bound
                if (abs(initial_lower_trial_energy_bound - elast)<=1.0e-6_real64 .and. &
                    radial_solution_methods(orbital_index)<=2) then
                    call evaluate_dirac_coulomb_orbital (orbital_principal_n(orbital_index), orbital_relativistic_kappa, &
                        asymptotic_nuclear_charge, &
                        & orbital_energy_parameters(orbital_index), trial_large_origin_parameter, &
                        & trial_large_component, trial_small_component, &
                        & trial_orbital_last_grid_index)
                    ! The analytic fallback has no inward/outward matching point.
                    matching_grid_index = 0
                    if (report_energy_reset) then
                        write (output_unit, '(" Returned hydrogenic function for ",i2,a2," with effective charge ",f7.3)') &
                            orbital_principal_n(orbital_index), orbital_symmetry_labels(orbital_index), asymptotic_nuclear_charge
                    end if
                    return
                end if
            end if
        end if
        ! Check on upper bound
        if (radial_solution_methods(orbital_index) <= 2) then
            if (orbital_energy_parameters(orbital_index) > upper_trial_energy_bound) then
                tenej = 10.0_real64*orbital_energy_parameters(orbital_index)
                upper_trial_energy_bound = min(tenej,twocsq)
                initial_upper_trial_energy_bound = upper_trial_energy_bound
                if (orbital_energy_parameters(orbital_index) > twocsq) then
                    write (error_unit, '(" orbital_energy_parameters(",1i2,1a2,") = ",es12.4e3,"; limited to 2*c^2 (twocsq)")') &
                        orbital_principal_n(orbital_index), orbital_symmetry_labels(orbital_index), &
                        & orbital_energy_parameters(orbital_index)
                    if (present(join)) join%reset = .true.
                    orbital_energy_parameters(orbital_index) = twocsq
                end if
            end if
        end if
        do
            solve_iteration = solve_iteration + 1
            trial_large_origin_parameter = current_radial_orbitals%origin_parameters(orbital_index)
            if (solve_iteration > 1) then
                ! Check that bounds are ordered correctly
                if (upper_trial_energy_bound <= lower_trial_energy_bound) write (error_unit, &
                    '(" Warning: difficulty with node-counting procedure"/,&
                    &" lower bound on energy (",es12.4e3,") exceeds upper bound (",1es12.4e3,&
                    &"); orbital_energy_parameters(",1i2,1a2,") = ",1es12.4e3)') &
                    lower_trial_energy_bound, upper_trial_energy_bound, orbital_principal_n(orbital_index), &
                        orbital_symmetry_labels(orbital_index), &
                    & orbital_energy_parameters(orbital_index&
                    )
                if (solve_iteration>maximum_solve_iterations .or. &
                    & upper_trial_energy_bound-lower_trial_energy_bound<1.0_real64/real(orbital_principal_n(orbital_index), &
                        kind=real64)**3) then
                    write (error_unit, '(" Method ",1i1," unable to solve for ",1i2,1a2," orbital")') &
                        radial_solution_methods(orbital_index), orbital_principal_n(orbital_index), &
                            orbital_symmetry_labels(orbital_index)
                    write (error_unit, '(" Iteration number: ",1i2,", limit: ",1i2,/, &
                        &" trial_large_origin_parameter = ",1es21.13e3,/,&
                        &" orbital_energy_parameters = ",1es21.13e3,", energy_correction = ",1es21.13e3,/, &
                        &" Lower bound on energy: ",1es21.13e3,&
                        &", upper bound: ",1es21.13e3,/," Join point: ",1i4,", Maximum tabulation point:",1i4,/,&
                        &" Number of nodes counted: ",1i2,", Correct number: ",1i2,/," Sign of P at first oscillation: ",&
                        &f3.0)') solve_iteration - 1, maximum_solve_iterations, trial_large_origin_parameter, &
                            orbital_energy_parameters(orbital_index), &
                            & energy_correction, lower_trial_energy_bound, upper_trial_energy_bound&
                        , matching_grid_index, integration_last_index, radial_node_count, &
                            expected_radial_node_counts(orbital_index), &
                            & first_oscillation_sign
                    issue%stage = "iteration_limit"
                    solve_failed = .true.
                    return
                end if
            end if
            ! Tabulate the radial equation coefficients and choose the matching point.
            issue%reason = binding_problem(orbital_energy_parameters(orbital_index), &
                radial_solution_methods(orbital_index),twocsq,.false.)
            if (issue%reason/="") then
                issue%stage = "trial_energy"
                solve_failed = .true.
                return
            end if
            call calculate_radial_dirac_coefficients(orbital_index,matching_grid_index,issue%reason)
            if (issue%reason/="") then
                issue%stage = "match_selection"
                issue%point = matching_grid_index
                solve_failed = .true.
                return
            end if
            if (diagnose) write(output_unit,'(2(a,i0),2(a,es25.17e3))') "SCF turning index=",orbital_index, &
                " match=",matching_grid_index," binding=",orbital_energy_parameters(orbital_index), &
                " lower=",lower_trial_energy_bound
            ! Set right-hand side to zero to form homogeneous equations;
            ! integrate homogeneous equations outwards and inwards; store
            ! small component at join point each time
            call clear_radial_inhomogeneous_terms (orbital_index)
            radial_equation_type = 1
            call solve_radial_origin (orbital_index, radial_equation_type, trial_large_origin_parameter, &
                pair%hp, trial_small_origin_parameter, pair%hq, solve_failed)
            if (solve_failed) then
                issue%stage = "homogeneous_origin"
                return
            end if
            call integrate_radial_outward(orbital_index,matching_grid_index,pair%hp, &
                pair%hq,solve_failed,issue%point)
            if (solve_failed) then
                issue%stage = "homogeneous_outward"
                return
            end if
            if (diagnose) call report_propagation(orbital_index,matching_grid_index)
            homogeneous_outward_match_small = pair%hq(matching_grid_index)
            ! Method 3 waits for the sourced outward solution before either
            ! backsolve. Other methods keep their independent boundary conditions.
            if (.not.paired) then
                issue%stage = "homogeneous_inward"
                call integrate_radial_inward (orbital_index, matching_grid_index, pair%hp, pair%hq, &
                    & homogeneous_last_grid_index,solve_failed,issue, &
                    report_energy_reset.and.detailed_scf)
                if (solve_failed) return
            end if
            ! The paired solve uses these sources only for the inhomogeneous column.
            call build_radial_inhomogeneous_terms (orbital_index)
            call solve_inhomogeneous_origin(orbital_index, trial_large_origin_parameter, &
                trial_large_component, trial_small_origin_parameter, trial_small_component, solve_failed)
            if (solve_failed) then
                issue%stage = "sourced_origin"
                return
            end if
            call integrate_radial_outward(orbital_index,matching_grid_index,trial_large_component, &
                trial_small_component,solve_failed,issue%point)
            if (solve_failed) then
                issue%stage = "sourced_outward"
                return
            end if
            inhomogeneous_outward_match_small = trial_small_component(matching_grid_index)
            if (paired) then
                call integrate_radial_inward(orbital_index,matching_grid_index,trial_large_component,trial_small_component, &
                    inhomogeneous_last_grid_index,solve_failed,issue,diagnose,pair)
                homogeneous_last_grid_index = inhomogeneous_last_grid_index
            else
                issue%stage = "sourced_inward"
                call integrate_radial_inward (orbital_index, matching_grid_index, trial_large_component, trial_small_component, &
                    inhomogeneous_last_grid_index,solve_failed,issue, &
                    report_energy_reset.and.detailed_scf)
            end if
            if (solve_failed) return
            homogeneous_inward_match_small = pair%hq(matching_grid_index)
            inhomogeneous_inward_match_small = trial_small_component(matching_grid_index)
            if (.not.all(ieee_is_finite([homogeneous_inward_match_small, homogeneous_outward_match_small, &
                    inhomogeneous_inward_match_small, inhomogeneous_outward_match_small]))) then
                issue%stage = "match_components"
                issue%point = matching_grid_index
                solve_failed = .true.
                return
            end if
            ! Determine energy adjustment for methods 1 and 2
            if (radial_solution_methods(orbital_index) <= 2) then
                radial_workspace_a(1) = 0.0_real64
                radial_workspace_a(2:inhomogeneous_last_grid_index) = &
                    & (trial_large_component(2:inhomogeneous_last_grid_index)**2 + &
                        trial_small_component(2:inhomogeneous_last_grid_index)**2) &
                    & *radial_grid_derivative(2:inhomogeneous_last_grid_index)
                integration_last_index = inhomogeneous_last_grid_index
                call integrate_radial_grid (dnorm)
                if (.not.positive_finite(dnorm,tiny(dnorm))) then
                    issue%stage = "sourced_norm"
                    solve_failed = .true.
                    return
                end if
                energy_correction = speed_of_light_au*trial_large_component(matching_grid_index)* &
                    (inhomogeneous_inward_match_small - &
                    & inhomogeneous_outward_match_small)/dnorm
            end if
            ! Generate the continuous solution
            combined_last_grid_index = max(homogeneous_last_grid_index,inhomogeneous_last_grid_index)
            matching_jump = homogeneous_inward_match_small - homogeneous_outward_match_small
            if (.not.positive_finite(abs(matching_jump),tiny(matching_jump))) then
                issue%stage = "match_jump"
                issue%point = matching_grid_index
                solve_failed = .true.
                return
            end if
            alfa = -(inhomogeneous_inward_match_small - inhomogeneous_outward_match_small)/matching_jump
            if (.not.ieee_is_finite(alfa)) then
                issue%stage = "match_factor"
                issue%point = matching_grid_index
                solve_failed = .true.
                return
            end if
            if (present(join)) then
                join%iterations = solve_iteration
                join%homogeneous_last = homogeneous_last_grid_index
                join%sourced_last = inhomogeneous_last_grid_index
                join%factor = alfa
                join%homogeneous_jump = matching_jump
                join%sourced_jump = inhomogeneous_inward_match_small-inhomogeneous_outward_match_small
                join%outward_q = inhomogeneous_outward_match_small+alfa*homogeneous_outward_match_small
                join%inward_q = inhomogeneous_inward_match_small+alfa*homogeneous_inward_match_small
            end if
            if (diagnose) call report_match(orbital_index,matching_grid_index, &
                [homogeneous_last_grid_index,inhomogeneous_last_grid_index], &
                [homogeneous_outward_match_small,homogeneous_inward_match_small], &
                [inhomogeneous_outward_match_small,inhomogeneous_inward_match_small],alfa, &
                pair%hp(:combined_last_grid_index),pair%hq(:combined_last_grid_index), &
                trial_large_component(:combined_last_grid_index),trial_small_component(:combined_last_grid_index))
            p0h = trial_large_origin_parameter
            trial_large_origin_parameter = trial_large_origin_parameter*(1.0_real64 + alfa)
            trial_large_component(:combined_last_grid_index) = trial_large_component(:combined_last_grid_index) + alfa* &
                pair%hp(:combined_last_grid_index)
            trial_small_component(:combined_last_grid_index) = trial_small_component(:combined_last_grid_index) + alfa* &
                pair%hq(:combined_last_grid_index)
            if (radial_solution_methods(orbital_index)==2 .or. radial_solution_methods(orbital_index)==4) then
                ! Set up right-hand side for variational equations; integrate
                ! variational equations outwards and inwards; store small
                ! component at join point each time
                origin_slope_parameter = 0.0_real64
                call build_variation_source_term (orbital_index)
                radial_equation_type = 3
                call solve_radial_origin (orbital_index, radial_equation_type, origin_slope_parameter, variation_large_component, &
                    & small_component_origin_coefficient, variation_small_component, solve_failed)
                if (solve_failed) then
                    issue%stage = "variation_origin"
                    return
                end if
                call integrate_radial_outward(orbital_index,matching_grid_index,variation_large_component, &
                    variation_small_component,solve_failed,issue%point)
                if (solve_failed) then
                    issue%stage = "variation_outward"
                    return
                end if
                outward_small_variation_at_match = variation_small_component(matching_grid_index)
                issue%stage = "variation_inward"
                call integrate_radial_inward (orbital_index, matching_grid_index, variation_large_component, &
                    variation_small_component, variation_last_grid_index,solve_failed,issue, &
                    report_energy_reset.and.detailed_scf)
                if (solve_failed) return
                inward_small_variation_at_match = variation_small_component(matching_grid_index)
                ! Generate continuous solutions
                combined_variation_last_grid_index = max(combined_last_grid_index,variation_last_grid_index)
                alfa = -(inward_small_variation_at_match - outward_small_variation_at_match)/matching_jump
                if (.not.ieee_is_finite(alfa)) then
                    issue%stage = "variation_factor"
                    issue%point = matching_grid_index
                    solve_failed = .true.
                    return
                end if
                variation_large_component(:combined_variation_last_grid_index) = &
                    variation_large_component(:combined_variation_last_grid_index) + &
                    & alfa*pair%hp(:combined_variation_last_grid_index)
                variation_small_component(:combined_variation_last_grid_index) = &
                    variation_small_component(:combined_variation_last_grid_index) + &
                    & alfa*pair%hq(:combined_variation_last_grid_index)
                radial_workspace_a(1) = 0.0_real64
                radial_workspace_a(2:combined_last_grid_index) = &
                    & radial_grid_derivative(2:combined_last_grid_index) &
                    & *(trial_large_component(2:combined_last_grid_index)**2 + trial_small_component(2:combined_last_grid_index)**2)
                integration_last_index = combined_last_grid_index
                call integrate_radial_grid (dnorm)
                integration_last_index = min(combined_last_grid_index,combined_variation_last_grid_index)
                radial_workspace_a(1) = 0.0_real64
                radial_workspace_a(2:integration_last_index) = &
                    radial_grid_derivative(2:integration_last_index)*(trial_large_component(2:integration_last_index)* &
                        variation_large_component(2:integration_last_index)+ &
                    trial_small_component(2:integration_last_index)*variation_small_component(2:integration_last_index))
                call integrate_radial_grid (trial_variation_overlap)
                radial_workspace_a(1) = 0.0_real64
                radial_workspace_a(2:combined_variation_last_grid_index) = &
                    & radial_grid_derivative(2:combined_variation_last_grid_index) &
                    & *(variation_large_component(2:combined_variation_last_grid_index)**2 + variation_small_component &
                        (2:combined_variation_last_grid_index)**2)
                integration_last_index = combined_variation_last_grid_index
                call integrate_radial_grid (variation_norm_squared)
                ! Determine deleps required to normalize new solution to
                ! first order: modified form of solution to a quadratic
                ! equation (see Press et al.)
                call normalization_step(trial_large_component(2:matching_grid_index), &
                    variation_large_component(2:matching_grid_index),variation_norm_squared, &
                    2.0_real64*trial_variation_overlap,dnorm-1.0_real64,radial_solution_methods(orbital_index)==4, &
                    energy_step,step_found)
                if (.not. step_found) then
                    issue%stage = "variation_step"
                    issue%point = matching_grid_index
                    solve_failed = .true.
                    return
                end if
                if (present(join)) then
                    join%outward_q = join%outward_q+energy_step*(outward_small_variation_at_match+ &
                        alfa*homogeneous_outward_match_small)
                    join%inward_q = join%inward_q+energy_step*(inward_small_variation_at_match+ &
                        alfa*homogeneous_inward_match_small)
                end if
                ! Generate new solution
                trial_orbital_last_grid_index = max(combined_last_grid_index,combined_variation_last_grid_index)
                trial_large_origin_parameter = trial_large_origin_parameter + energy_step*alfa*p0h
                trial_large_component(2:trial_orbital_last_grid_index) = &
                    trial_large_component(2:trial_orbital_last_grid_index) + energy_step*variation_large_component &
                        (2:trial_orbital_last_grid_index)
                trial_small_component(2:trial_orbital_last_grid_index) = &
                    trial_small_component(2:trial_orbital_last_grid_index) + energy_step*variation_small_component &
                        (2:trial_orbital_last_grid_index)
            else
                trial_orbital_last_grid_index = combined_last_grid_index
            end if

            if (.not.all(ieee_is_finite(trial_large_component(:trial_orbital_last_grid_index))) .or. &
                .not.all(ieee_is_finite(trial_small_component(:trial_orbital_last_grid_index)))) then
                issue%stage = "spinor"
                issue%point = findloc(.not.ieee_is_finite(trial_large_component(:trial_orbital_last_grid_index)).or. &
                    .not.ieee_is_finite(trial_small_component(:trial_orbital_last_grid_index)),.true.,dim=1)
                solve_failed = .true.
                return
            end if
            if (diagnose) call report_combination(orbital_index,matching_grid_index,combined_last_grid_index, &
                trial_large_component,trial_small_component,alfa,pair)
            if (rmcdhf_debug_flags(23)) call print_radial_wavefunction (orbital_index)
            ! Count large-component nodes and obtain the sign of the first oscillation.
            call count_radial_nodes (trial_large_component, trial_orbital_last_grid_index, radial_node_count, &
                & first_oscillation_sign)

            if (rmcdhf_debug_flags(22)) then
                call ensure_debug_output()
                write (angular_debug_unit, '(" Iteration number: ",1i2,", limit: ",1i2,/, &
                    &" trial_large_origin_parameter = ",1es21.13e3,/&
                    &," orbital_energy_parameters = ",1es21.13e3,", energy_correction = ",1es21.13e3,/, &
                    &" Lower bound on energy: ",1es21.13e3,&
                    &", upper bound: ",1es21.13e3,/," Join point: ",1i4,", Maximum tabulation point:",1i4,/,&
                    &" Number of nodes counted: ",1i2,", Correct number: ",1i2,/," Sign of P at first oscillation: ",f3.0)') &
                    solve_iteration, maximum_solve_iterations, trial_large_origin_parameter, &
                        orbital_energy_parameters(orbital_index), &
                        & energy_correction, lower_trial_energy_bound, &
                    upper_trial_energy_bound, matching_grid_index, integration_last_index, radial_node_count, &
                        expected_radial_node_counts(orbital_index), &
                        & first_oscillation_sign
            end if
            ! Proceed according to method
            if (radial_solution_methods(orbital_index) > 2) then
                if (check .and. first_oscillation_sign<0.0_real64) then
                    orbital_sign_reversal_count = 1
                    trial_large_origin_parameter = -trial_large_origin_parameter
                    trial_large_component(2:trial_orbital_last_grid_index) = -trial_large_component(2:trial_orbital_last_grid_index)
                    trial_small_component(2:trial_orbital_last_grid_index) = -trial_small_component(2:trial_orbital_last_grid_index)
                end if
            else
                node_count_difference = radial_node_count - expected_radial_node_counts(orbital_index)
                effective_principal_n = radial_node_count + orbital_l(orbital_index) + 1
                call update_trial_orbital_energy (orbital_index, first_oscillation_sign, effective_principal_n, &
                    & node_count_difference, &
                    & energy_correction, &
                    & solve_failed, orbital_sign_reversal_count)
                if (solve_failed) cycle
            end if
            exit
        end do
    end subroutine solve_radial_orbital

    ! Solve ||u + step*v||^2 = 1. Method 2 retains its historical
    ! minimum-norm step when no real root exists. Method 4 must have a root.
    subroutine normalization_step(component,variation,quadratic,linear,constant,require_root,step,found)
        use, intrinsic :: iso_fortran_env, only: real64
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
        real(real64), intent(in) :: component(:),variation(:),quadratic,linear,constant
        logical, intent(in) :: require_root
        real(real64), intent(out) :: step
        logical, intent(out) :: found
        real(real64) :: a,b,c,scale,discriminant,numerator,root1,root2

        found = .false.
        step = 0.0_real64
        if (.not.all(ieee_is_finite([quadratic,linear,constant]))) return
        if (quadratic <= 0.0_real64 .or. size(component) /= size(variation) .or. size(component)==0) return
        if (.not.all(ieee_is_finite(component)) .or. .not.all(ieee_is_finite(variation))) return
        a = quadratic
        b = linear
        c = constant
        scale = max(a,abs(b),abs(c))
        if (scale > sqrt(huge(scale))/4 .or. scale < sqrt(tiny(scale))) then
            a = a/scale
            b = b/scale
            c = c/scale
        end if
        if (a <= tiny(a)) return
        discriminant = b*b - 4.0_real64*a*c
        if (discriminant <= 0.0_real64) then
            if (require_root .and. discriminant < 0.0_real64) return
            if (abs(b)>0.0_real64 .and. exponent(abs(b))-exponent(a) >= maxexponent(a)-1) return
            step = -b/(a+a)
            found = ieee_is_finite(step)
            return
        end if
        numerator = -0.5_real64*(b+sign(sqrt(discriminant),b))
        if (abs(numerator) <= tiny(numerator)) return
        if (exponent(abs(c))-exponent(abs(numerator)) >= maxexponent(c)-1 .and. abs(c)>0.0_real64) return
        if (exponent(abs(numerator))-exponent(a) >= maxexponent(a)-1) return
        root1 = c/numerator
        root2 = numerator/a
        call choose_variation_step(component,variation,root1,root2,step,found)
    end subroutine normalization_step

    subroutine choose_variation_step(component, variation, root1, root2, step, found)
        use, intrinsic :: iso_fortran_env, only: real64
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
        real(real64), intent(in) :: component(:), variation(:), root1, root2
        real(real64), intent(out) :: step
        logical, intent(out) :: found
        integer :: sample_index, peak, positive_peak
        real(real64) :: test1, test2

        step = 0.0_real64
        found = .false.
        if (size(component) == 0 .or. size(variation)/=size(component)) return
        peak = 1
        positive_peak = 1
        do sample_index = 2, size(component)
            if (abs(component(sample_index)) > abs(component(peak))) peak = sample_index
            if (component(sample_index) > component(positive_peak)) positive_peak = sample_index
        end do
        if (abs(component(peak)) <= 0.0_real64) return
        if (component(positive_peak) > 0.0_real64) then
            if (abs(component(peak))/component(positive_peak) < 10.0_real64) peak = positive_peak
        end if

        test1 = component(peak) + root1*variation(peak)
        test2 = component(peak) + root2*variation(peak)
        if (.not.ieee_is_finite(test1) .or. .not.ieee_is_finite(test2)) return
        ! Prefer a positive amplitude. Within a common sign, keep the
        ! smaller magnitude, preserving the original second-root tie break.
        if (test1 > 0.0_real64 .and. test2 > 0.0_real64) then
            step = merge(root1, root2, test1 < test2)
        else if (test1 > 0.0_real64) then
            step = root1
        else if (test2 > 0.0_real64) then
            step = root2
        else if (test1 < 0.0_real64 .and. test2 < 0.0_real64) then
            step = merge(root1, root2, test1 > test2)
        else
            ! A node at the matching component supplies no positive phase.
            return
        end if
        found = .true.
    end subroutine choose_variation_step
end module solve_radial_orbital_interface
