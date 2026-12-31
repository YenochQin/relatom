! Steps 2 and 3 of the radial iteration. All solution methods share the
! matching, normalisation, node-count and energy-update kernels.
module radial_trial_steps
    use radial_node_count, only: count_radial_nodes
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use radial_status, only: radial_issue, binding_problem, positive_finite
    use, intrinsic :: iso_fortran_env, only: real64, error_unit, output_unit
    use grasp_parameters,    only: max_radial_points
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
    use estimate_orbital_energy_interface, only: estimate_orbital_energy
    use dirac_coulomb_radial_orbital, only: evaluate_dirac_coulomb_orbital
    use radial_dirac_coefficients, only: calculate_radial_dirac_coefficients
    use clear_radial_inhomogeneous_terms_interface, only: clear_radial_inhomogeneous_terms
    use radial_origin_solution, only: solve_radial_origin
    use integrate_radial_outward_interface, only: integrate_radial_outward
    use integrate_radial_inward_interface, only: paired_tail
    use build_radial_inhomogeneous_terms_interface, only: build_radial_inhomogeneous_terms, &
        solve_inhomogeneous_origin
    use radial_quadrature, only: integrate_radial_grid
    use build_variation_source_term_interface, only: build_variation_source_term
    use update_trial_orbital_energy_interface, only: update_trial_orbital_energy
    implicit none (type,external)
    private
    public :: prepare_trial, bound_energy, select_match, propagate_homogeneous, propagate_source
    public :: match_columns, combine_columns, variation_source, variation_step, update_variation
    public :: check_spinor, count_nodes, update_energy, choose_variation_step, normalization_step

    type, public :: radial_trial
        type(paired_tail) :: pair
        type(radial_issue) :: issue
        real(real64) :: vp(max_radial_points),vq(max_radial_points)
        real(real64) :: ceiling,old_energy,first_sign,h_out,h_in,s_out,s_in,v_out,v_in
        real(real64) :: factor,origin,step,jump,correction=0
        integer :: k,kappa,reversals,limit,iteration,match=0,nodes=0,h_last,s_last,last,v_last,variation_end
        logical :: invert,paired,failed,analytic=.false.
    end type
contains
    subroutine prepare_trial(trial)
        type(radial_trial), intent(inout) :: trial

        trial%invert = .not.suppress_radial_inversion(trial%k)
        trial%failed = .false.
        trial%iteration = 0
        trial%kappa = orbital_kappa(trial%k)
        trial%ceiling = 2.0_real64*speed_of_light_au*speed_of_light_au
        trial%limit = max(minimum_radial_solver_iterations,3*orbital_principal_n(trial%k))
        call estimate_orbital_energy (trial%k)
        trial%old_energy = orbital_energy_parameters(trial%k)
        trial%paired = radial_solution_methods(trial%k)==3
    end subroutine prepare_trial

    subroutine bound_energy(trial,report_energy_reset)
        type(radial_trial), intent(inout) :: trial
        logical, intent(in) :: report_energy_reset
        real(real64) :: tenej

        trial%issue%reason = binding_problem(orbital_energy_parameters(trial%k), &
            radial_solution_methods(trial%k),trial%ceiling,.true.)
        if (trial%issue%reason/="") then
            trial%issue%stage = "trial_energy"
            trial%failed = .true.
            return
        end if
        ! Checks on lower bounds
        if (orbital_energy_parameters(trial%k) < lower_trial_energy_bound) then
            if (orbital_energy_parameters(trial%k) > 0.0_real64) then
                lower_trial_energy_bound = orbital_energy_parameters(trial%k)
            else
                if (report_energy_reset) then
                    write (error_unit, '("orbital_energy_parameters(",i0,a,")=",es12.4e3,"; reset to lower_trial_energy_bound")') &
                        orbital_principal_n(trial%k), trim(orbital_symmetry_labels(trial%k)), &
                        orbital_energy_parameters(trial%k)
                end if
                orbital_energy_parameters(trial%k) = lower_trial_energy_bound
                if (abs(initial_lower_trial_energy_bound - trial%old_energy)<=1.0e-6_real64 .and. &
                    radial_solution_methods(trial%k)<=2) then
                    call evaluate_dirac_coulomb_orbital (orbital_principal_n(trial%k), trial%kappa, &
                        asymptotic_nuclear_charge, &
                        & orbital_energy_parameters(trial%k), trial_large_origin_parameter, &
                        & trial_large_component, trial_small_component, &
                        & trial_orbital_last_grid_index)
                    ! The analytic fallback has no inward/outward matching point.
                    trial%match = 0
                    if (report_energy_reset) then
                        write (output_unit, '(" Returned hydrogenic function for ",i2,a2," with effective charge ",f7.3)') &
                            orbital_principal_n(trial%k), orbital_symmetry_labels(trial%k), asymptotic_nuclear_charge
                    end if
                    trial%analytic=.true.
                    return
                end if
            end if
        end if
        ! Check on upper bound
        if (radial_solution_methods(trial%k) <= 2) then
            if (orbital_energy_parameters(trial%k) > upper_trial_energy_bound) then
                tenej = 10.0_real64*orbital_energy_parameters(trial%k)
                upper_trial_energy_bound = min(tenej,trial%ceiling)
                initial_upper_trial_energy_bound = upper_trial_energy_bound
                if (orbital_energy_parameters(trial%k) > trial%ceiling) then
                    write (error_unit, '(" orbital_energy_parameters(",1i2,1a2,") = ",es12.4e3,"; limited to 2*c^2 (twocsq)")') &
                        orbital_principal_n(trial%k), orbital_symmetry_labels(trial%k), &
                        & orbital_energy_parameters(trial%k)
                    orbital_energy_parameters(trial%k) = trial%ceiling
                end if
            end if
        end if
    end subroutine bound_energy

    subroutine select_match(trial)
        type(radial_trial), intent(inout) :: trial

        trial%iteration = trial%iteration + 1
        trial_large_origin_parameter = current_radial_orbitals%origin_parameters(trial%k)
        if (trial%iteration > 1) then
            ! Check that bounds are ordered correctly
            if (upper_trial_energy_bound <= lower_trial_energy_bound) write (error_unit, &
                '(" Warning: difficulty with node-counting procedure"/,&
                &" lower bound on energy (",es12.4e3,") exceeds upper bound (",1es12.4e3,&
                &"); orbital_energy_parameters(",1i2,1a2,") = ",1es12.4e3)') &
                lower_trial_energy_bound, upper_trial_energy_bound, orbital_principal_n(trial%k), &
                    orbital_symmetry_labels(trial%k), &
                & orbital_energy_parameters(trial%k&
                )
            if (trial%iteration>trial%limit .or. &
                & upper_trial_energy_bound-lower_trial_energy_bound<1.0_real64/real(orbital_principal_n(trial%k), &
                    kind=real64)**3) then
                write (error_unit, '(" Method ",1i1," unable to solve for ",1i2,1a2," orbital")') &
                    radial_solution_methods(trial%k), orbital_principal_n(trial%k), &
                        orbital_symmetry_labels(trial%k)
                write (error_unit, '(" Iteration number: ",1i2,", limit: ",1i2,/, &
                    &" trial_large_origin_parameter = ",1es21.13e3,/,&
                    &" orbital_energy_parameters = ",1es21.13e3,", energy_correction = ",1es21.13e3,/, &
                    &" Lower bound on energy: ",1es21.13e3,&
                    &", upper bound: ",1es21.13e3,/," Join point: ",1i4,", Maximum tabulation point:",1i4,/,&
                    &" Number of nodes counted: ",1i2,", Correct number: ",1i2,/," Sign of P at first oscillation: ",&
                    &f3.0)') trial%iteration - 1, trial%limit, trial_large_origin_parameter, &
                        orbital_energy_parameters(trial%k), &
                        & trial%correction, lower_trial_energy_bound, upper_trial_energy_bound&
                    , trial%match, integration_last_index, trial%nodes, &
                        expected_radial_node_counts(trial%k), &
                        & trial%first_sign
                trial%issue%stage = "iteration_limit"
                trial%failed = .true.
                return
            end if
        end if
        ! Tabulate the radial equation coefficients and choose the matching point.
        trial%issue%reason = binding_problem(orbital_energy_parameters(trial%k), &
            radial_solution_methods(trial%k),trial%ceiling,.false.)
        if (trial%issue%reason/="") then
            trial%issue%stage = "trial_energy"
            trial%failed = .true.
            return
        end if
        call calculate_radial_dirac_coefficients(trial%k,trial%match,trial%issue%reason)
        if (trial%issue%reason/="") then
            trial%issue%stage = "match_selection"
            trial%issue%point = trial%match
            trial%failed = .true.
            return
        end if
    end subroutine select_match

    subroutine propagate_homogeneous(trial)
        type(radial_trial), intent(inout) :: trial
        integer :: radial_equation_type

        ! Set right-hand side to zero to form homogeneous equations;
        ! integrate homogeneous equations outwards and inwards; store
        ! small component at join point each time
        call clear_radial_inhomogeneous_terms()
        radial_equation_type = 1
        call solve_radial_origin (trial%k, radial_equation_type, trial_large_origin_parameter, &
            trial%pair%hp, trial_small_origin_parameter, trial%pair%hq, trial%failed)
        if (trial%failed) then
            trial%issue%stage = "homogeneous_origin"
            return
        end if
        call integrate_radial_outward(trial%k,trial%match,trial%pair%hp, &
            trial%pair%hq,trial%failed,trial%issue%point)
        if (trial%failed) then
            trial%issue%stage = "homogeneous_outward"
            return
        end if
        trial%h_out = trial%pair%hq(trial%match)
    end subroutine propagate_homogeneous

    subroutine propagate_source(trial)
        type(radial_trial), intent(inout) :: trial

        ! The trial%paired solve uses these sources only for the inhomogeneous column.
        call build_radial_inhomogeneous_terms()
        call solve_inhomogeneous_origin(trial%k, trial_large_origin_parameter, &
            trial_large_component, trial_small_origin_parameter, trial_small_component, trial%failed)
        if (trial%failed) then
            trial%issue%stage = "sourced_origin"
            return
        end if
        call integrate_radial_outward(trial%k,trial%match,trial_large_component, &
            trial_small_component,trial%failed,trial%issue%point)
        if (trial%failed) then
            trial%issue%stage = "sourced_outward"
            return
        end if
        trial%s_out = trial_small_component(trial%match)
    end subroutine propagate_source

    subroutine match_columns(trial)
        type(radial_trial), intent(inout) :: trial
        real(real64) :: dnorm

        trial%h_in = trial%pair%hq(trial%match)
        trial%s_in = trial_small_component(trial%match)
        if (.not.all(ieee_is_finite([trial%h_in, trial%h_out, &
                trial%s_in, trial%s_out]))) then
            trial%issue%stage = "match_components"
            trial%issue%point = trial%match
            trial%failed = .true.
            return
        end if
        ! Determine energy adjustment for methods 1 and 2
        if (radial_solution_methods(trial%k) <= 2) then
            radial_workspace_a(1) = 0.0_real64
            radial_workspace_a(2:trial%s_last) = &
                & (trial_large_component(2:trial%s_last)**2 + &
                    trial_small_component(2:trial%s_last)**2) &
                & *radial_grid_derivative(2:trial%s_last)
            integration_last_index = trial%s_last
            call integrate_radial_grid (dnorm)
            if (.not.positive_finite(dnorm,tiny(dnorm))) then
                trial%issue%stage = "sourced_norm"
                trial%failed = .true.
                return
            end if
            trial%correction = speed_of_light_au*trial_large_component(trial%match)* &
                (trial%s_in - &
                & trial%s_out)/dnorm
        end if
        ! Generate the continuous solution
        trial%last = max(trial%h_last,trial%s_last)
        trial%jump = trial%h_in - trial%h_out
        if (.not.positive_finite(abs(trial%jump),tiny(trial%jump))) then
            trial%issue%stage = "match_jump"
            trial%issue%point = trial%match
            trial%failed = .true.
            return
        end if
        trial%factor = -(trial%s_in - trial%s_out)/trial%jump
        if (.not.ieee_is_finite(trial%factor)) then
            trial%issue%stage = "match_factor"
            trial%issue%point = trial%match
            trial%failed = .true.
            return
        end if
    end subroutine match_columns

    subroutine combine_columns(trial)
        type(radial_trial), intent(inout) :: trial

        trial%origin = trial_large_origin_parameter
        trial_large_origin_parameter = trial_large_origin_parameter*(1.0_real64 + trial%factor)
        trial_large_component(:trial%last) = trial_large_component(:trial%last) + trial%factor* &
            trial%pair%hp(:trial%last)
        trial_small_component(:trial%last) = trial_small_component(:trial%last) + trial%factor* &
            trial%pair%hq(:trial%last)
    end subroutine combine_columns

    subroutine variation_source(trial)
        type(radial_trial), intent(inout) :: trial
        integer :: radial_equation_type
        real(real64) :: origin_slope_parameter,small_component_origin_coefficient

        ! Set up right-hand side for variational equations; integrate
        ! variational equations outwards and inwards; store small
        ! component at join point each time
        origin_slope_parameter = 0.0_real64
        call build_variation_source_term (trial%k)
        radial_equation_type = 3
        call solve_radial_origin (trial%k, radial_equation_type, origin_slope_parameter, trial%vp, &
            & small_component_origin_coefficient, trial%vq, trial%failed)
        if (trial%failed) then
            trial%issue%stage = "variation_origin"
            return
        end if
        call integrate_radial_outward(trial%k,trial%match,trial%vp, &
            trial%vq,trial%failed,trial%issue%point)
        if (trial%failed) then
            trial%issue%stage = "variation_outward"
            return
        end if
        trial%v_out = trial%vq(trial%match)
    end subroutine variation_source

    subroutine variation_step(trial)
        type(radial_trial), intent(inout) :: trial
        real(real64) :: dnorm,trial_variation_overlap,variation_norm_squared
        logical :: step_found

        trial%v_in = trial%vq(trial%match)
        ! Generate continuous solutions
        trial%variation_end = max(trial%last,trial%v_last)
        trial%factor = -(trial%v_in - trial%v_out)/trial%jump
        if (.not.ieee_is_finite(trial%factor)) then
            trial%issue%stage = "variation_factor"
            trial%issue%point = trial%match
            trial%failed = .true.
            return
        end if
        trial%vp(:trial%variation_end) = &
            trial%vp(:trial%variation_end) + &
            & trial%factor*trial%pair%hp(:trial%variation_end)
        trial%vq(:trial%variation_end) = &
            trial%vq(:trial%variation_end) + &
            & trial%factor*trial%pair%hq(:trial%variation_end)
        radial_workspace_a(1) = 0.0_real64
        radial_workspace_a(2:trial%last) = &
            & radial_grid_derivative(2:trial%last) &
            & *(trial_large_component(2:trial%last)**2 + trial_small_component(2:trial%last)**2)
        integration_last_index = trial%last
        call integrate_radial_grid (dnorm)
        integration_last_index = min(trial%last,trial%variation_end)
        radial_workspace_a(1) = 0.0_real64
        radial_workspace_a(2:integration_last_index) = &
            radial_grid_derivative(2:integration_last_index)*(trial_large_component(2:integration_last_index)* &
                trial%vp(2:integration_last_index)+ &
            trial_small_component(2:integration_last_index)*trial%vq(2:integration_last_index))
        call integrate_radial_grid (trial_variation_overlap)
        radial_workspace_a(1) = 0.0_real64
        radial_workspace_a(2:trial%variation_end) = &
            & radial_grid_derivative(2:trial%variation_end) &
            & *(trial%vp(2:trial%variation_end)**2 + trial%vq &
                (2:trial%variation_end)**2)
        integration_last_index = trial%variation_end
        call integrate_radial_grid (variation_norm_squared)
        ! Determine deleps required to normalize new solution to
        ! first order: modified form of solution to a quadratic
        ! equation (see Press et al.)
        call normalization_step(trial_large_component(2:trial%match), &
            trial%vp(2:trial%match),variation_norm_squared, &
            2.0_real64*trial_variation_overlap,dnorm-1.0_real64,radial_solution_methods(trial%k)==4, &
            trial%step,step_found)
        if (.not. step_found) then
            trial%issue%stage = "variation_step"
            trial%issue%point = trial%match
            trial%failed = .true.
            return
        end if
    end subroutine variation_step

    subroutine update_variation(trial)
        type(radial_trial), intent(inout) :: trial

        ! Generate new solution
        trial_orbital_last_grid_index = max(trial%last,trial%variation_end)
        trial_large_origin_parameter = trial_large_origin_parameter + trial%step*trial%factor*trial%origin
        trial_large_component(2:trial_orbital_last_grid_index) = &
            trial_large_component(2:trial_orbital_last_grid_index) + trial%step*trial%vp &
                (2:trial_orbital_last_grid_index)
        trial_small_component(2:trial_orbital_last_grid_index) = &
            trial_small_component(2:trial_orbital_last_grid_index) + trial%step*trial%vq &
                (2:trial_orbital_last_grid_index)
    end subroutine update_variation

    subroutine check_spinor(trial)
        type(radial_trial), intent(inout) :: trial

        if (.not.all(ieee_is_finite(trial_large_component(:trial_orbital_last_grid_index))) .or. &
            .not.all(ieee_is_finite(trial_small_component(:trial_orbital_last_grid_index)))) then
            trial%issue%stage = "spinor"
            trial%issue%point = findloc(.not.ieee_is_finite(trial_large_component(:trial_orbital_last_grid_index)).or. &
                .not.ieee_is_finite(trial_small_component(:trial_orbital_last_grid_index)),.true.,dim=1)
            trial%failed = .true.
            return
        end if
    end subroutine check_spinor

    subroutine count_nodes(trial)
        type(radial_trial), intent(inout) :: trial

        ! Count large-component nodes and obtain the sign of the first oscillation.
        call count_radial_nodes (trial_large_component, trial_orbital_last_grid_index, trial%nodes, &
            & trial%first_sign)
    end subroutine count_nodes

    subroutine update_energy(trial)
        type(radial_trial), intent(inout) :: trial
        integer :: node_count_difference,effective_principal_n

        ! Proceed according to method
        if (radial_solution_methods(trial%k) > 2) then
            if (trial%invert .and. trial%first_sign<0.0_real64) then
                trial%reversals = 1
                trial_large_origin_parameter = -trial_large_origin_parameter
                trial_large_component(2:trial_orbital_last_grid_index) = -trial_large_component(2:trial_orbital_last_grid_index)
                trial_small_component(2:trial_orbital_last_grid_index) = -trial_small_component(2:trial_orbital_last_grid_index)
            end if
        else
            node_count_difference = trial%nodes - expected_radial_node_counts(trial%k)
            effective_principal_n = trial%nodes + orbital_l(trial%k) + 1
            call update_trial_orbital_energy (trial%k, trial%first_sign, effective_principal_n, &
                & node_count_difference, &
                & trial%correction, &
                & trial%failed, trial%reversals)
        end if
    end subroutine update_energy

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
end module radial_trial_steps
