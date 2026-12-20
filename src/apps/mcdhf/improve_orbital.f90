! Update one radial orbital and its energy during the SCF iteration.
module improve_orbital_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: improve_orbital
contains

    subroutine improve_orbital(extended_optimal_level, orbital_index, sort_by_self_consistency, &
        maximum_orbital_damping,trace)
        ! Module dependencies
        use scf_iteration_output, only: write_orbital_update
        use, intrinsic :: iso_fortran_env, only: real64, error_unit
        use scf_policy, only: fixed_weight, detailed_scf
        use scf_diagnostics, only: sweep_trace
        use scf_damping_factors, only: orbital_damping_factors
        use atomic_calculation_state, only: working_tolerance, orbital_updates_per_scf_iteration
        use radial_grid_state, only: radial_point_count
        use radial_dirac_workspace, only: trial_orbital_last_grid_index, trial_large_component, trial_large_origin_parameter, &
            trial_small_component
        use serial_mpi_context, only: mpi_rank
        use orbital_csf_basis, only: orbital_count, orbital_energy_parameters, orbital_origin_exponents, orbital_principal_n, &
            orbital_symmetry_labels
        use scf_orthogonality_control, only: enforce_orbital_orthogonality
        use scf_iteration_state, only: radial_solution_methods, orbital_self_consistency_errors
        use radial_wavefunctions, only: orbitals => current_radial_orbitals

        ! Procedure interfaces
        use build_orbital_potential_interface, only: build_orbital_potential
        use calculate_deferred_corrections_interface, only: calculate_deferred_corrections
        use radial_trial_control, only: solve_scf_trial, align_damped_trial

        ! Module dependencies
        use radial_orbital_orthogonalization, only: orthogonalize_radial_orbitals

        ! Procedure interfaces
        use solve_hamiltonian_blocks_interface, only: solve_hamiltonian_blocks
        use update_scf_mixing_interface, only: update_scf_mixing
        use calculate_lagrange_multipliers_interface, only: calculate_lagrange_multipliers

        ! Module dependencies

        ! Procedure interfaces
        use evaluate_radial_self_consistency_interface, only: evaluate_radial_self_consistency
        use check_orbital_damping_interface, only: check_orbital_damping
        use damp_orbital_update_interface, only: damp_orbital_update
        use orthogonalize_same_kappa_orbitals_interface, only: orthogonalize_same_kappa_orbitals
        implicit none (type, external)

        ! Arguments
        type(sweep_trace), intent(inout) :: trace
        integer, intent(in) :: orbital_index
        real(real64) , intent(inout) :: maximum_orbital_damping
        logical, intent(in) :: extended_optimal_level
        logical :: sort_by_self_consistency

        ! Local constants
        real(real64), parameter :: method_switch_norm_error_threshold = 2.0e-1_real64
        real(real64), parameter :: method_switch_energy_change_threshold = 5.0e-3_real64
        real(real64), parameter :: iteration_reduction_energy_threshold = 1.0e-4_real64

        ! Local declarations
        integer :: potential_grid_point_count, orbital_sign_reversal_count, matching_grid_index, &
            & radial_node_count, orthogonalization_orbital_count
        real(real64) :: origin_exponent, old_orbital_energy, radial_norm_squared, &
            normalization_factor, relative_energy_change, normalization_error, orbital_damping_factor
        logical :: solve_failed, recording


        recording = detailed_scf .and. mpi_rank==0
        if (recording) call trace%begin_update(orbital_index)
        origin_exponent = orbital_origin_exponents(orbital_index)
        do
            if (recording) trace%attempt = trace%attempt+1
            old_orbital_energy = orbital_energy_parameters(orbital_index)
            ! Assemble the direct, exchange, and constraint terms for the radial equation.
            potential_grid_point_count = radial_point_count
            call build_orbital_potential (extended_optimal_level, orbital_index, potential_grid_point_count)
            ! Calculate deferred corrections
            call calculate_deferred_corrections (orbital_index)
            ! Solve the Dirac equation
            orbital_sign_reversal_count = 0
            call solve_scf_trial(orbital_index,solve_failed,orbital_sign_reversal_count,matching_grid_index, &
                radial_node_count,mpi_rank == 0,radial_norm_squared)
            ! Upon failure issue message; take corrective action if possible
            if (solve_failed) then
                if (recording) write(*,'(4(a,i0))') "SCF failed iter=",trace%iteration," update=",trace%update, &
                    " attempt=",trace%attempt," index=",orbital_index
                if (mpi_rank == 0) write (error_unit, '(/," Failure; equation for orbital ",1i2,1a2,&
                    &" could not be solved using method ",1i1)') &
                    orbital_principal_n(orbital_index), orbital_symmetry_labels(orbital_index), &
                        radial_solution_methods(orbital_index)
                if (radial_solution_methods(orbital_index) >= 3) then
                    error stop "Invalid correlation orbital trial"
                end if
                if (radial_solution_methods(orbital_index) /= 2) then
                    radial_solution_methods(orbital_index) = 2
                    call orthogonalize_radial_orbitals
                    call calculate_lagrange_multipliers (extended_optimal_level)
                    cycle
                else
                    if (mpi_rank == 0) write (error_unit, '(/,/," ****** Error in SUBROUTINE improve_orbital ******"/,&
                        &" Convergence not obtained"/)')
                    error stop
                end if
            end if
            ! Measure the orbital change using the square root of its occupation as a weight.

            call evaluate_radial_self_consistency (orbital_index)
            if (recording) call trace%raw_trial(orbital_index,sqrt(radial_norm_squared),matching_grid_index)
            ! Normalize
            normalization_factor = 1.0_real64/sqrt(radial_norm_squared)
            trial_large_origin_parameter = trial_large_origin_parameter*normalization_factor
            trial_large_component(:trial_orbital_last_grid_index) = trial_large_component(:trial_orbital_last_grid_index)* &
                normalization_factor
            trial_small_component(:trial_orbital_last_grid_index) = trial_small_component(:trial_orbital_last_grid_index)* &
                normalization_factor
            ! Check if different method should be used or if improvement
            ! count should be reduced
            relative_energy_change = abs(1.0_real64 - old_orbital_energy/orbital_energy_parameters(orbital_index))
            if (radial_solution_methods(orbital_index) == 1) then
                normalization_error = max(abs(1.0_real64 - sqrt(radial_norm_squared)),abs(normalization_factor - 1.0_real64))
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
        ! Damp the orbital --- if not converged
        if (fixed_weight >= 0.0_real64 .or. orbital_self_consistency_errors(orbital_index) > working_tolerance) then
            call check_orbital_damping(orbital_index, old_orbital_energy, orbital_damping_factors(orbital_index))
            orbital_damping_factor = abs(orbital_damping_factors(orbital_index))
        else
            orbital_damping_factor = 0.0_real64                           ! take the whole new orbital
        end if
        if (recording) call trace%trial(orbital_index,sqrt(radial_norm_squared),orbital_damping_factor,old_orbital_energy)
        call align_damped_trial(orbital_index,orbital_damping_factor,orbital_sign_reversal_count, &
            mpi_rank == 0)
        call damp_orbital_update(orbital_index,orbital_sign_reversal_count,orbital_damping_factor, &
            recording=recording)
        if (recording) call trace%stage(orbital_index,"damped")

        ! Orthogonalize all orbitals of the same kappa in the order
        ! fixed, spectroscopic, correlation orbitals. The order of
        ! orbitals in the latter two classes are sorted according
        ! to their self-consistency and energy.

        if (enforce_orbital_orthogonality) then
            orthogonalization_orbital_count = orbital_count
            call orthogonalize_same_kappa_orbitals (orthogonalization_orbital_count, orbital_index, &
                sort_by_self_consistency,recording)
            if (recording) call trace%stage(orbital_index,"orthogonalized")
        end if
        if (mpi_rank == 0) call write_orbital_update(orbital_index, sqrt(radial_norm_squared)-1, &
            orbital_damping_factor, matching_grid_index)
        maximum_orbital_damping = max(maximum_orbital_damping,abs(orbital_damping_factor))

        return
    end subroutine improve_orbital
end module improve_orbital_interface
