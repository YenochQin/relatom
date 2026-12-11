! Coordinate an orbital update using potentials assembled across MPI ranks.
module improve_orbital_mpi_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: improve_orbital_mpi
contains

    subroutine improve_orbital_mpi (extended_optimal_level, orbital_index, sort_by_self_consistency, maximum_orbital_damping)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64, error_unit, output_unit
        use rmcdhf_mcp_io, only: mcp_now, profile_stage
        use scf_damping_factors, only: orbital_damping_factors
        use atomic_calculation_state, only: working_tolerance, orbital_updates_per_scf_iteration
        use radial_grid_state, only: radial_point_count, radial_grid_derivative
        use radial_dirac_workspace, only: trial_orbital_last_grid_index, trial_large_component, trial_large_origin_parameter, &
            trial_small_component
        use mpi_state, only: mpi_allgather, mpi_allgatherv, mpi_comm_world, mpi_double_precision, mpi_error_code, &
            mpi_integer, mpi_process_count, mpi_rank
        use orbital_csf_basis, only: orbital_count, orbital_energy_parameters, orbital_origin_exponents, orbital_principal_n, &
            orbital_symmetry_labels
        use mpi_element_counts, only: mpi_gather_displacements
        use scf_orthogonality_control, only: enforce_orbital_orthogonality
        use scf_iteration_state, only: reserve_potential_coefficients, &
            radial_solution_methods, orbital_self_consistency_errors, direct_coefficient_count, &
            direct_coefficient_capacity, direct_coefficients, direct_orbital_indices
        use radial_quadrature_workspace, only: integration_last_index, radial_workspace_a
        use radial_wavefunctions, only: orbitals => current_radial_orbitals

        ! Procedure interfaces
        use build_orbital_potential_mpi_interface, only: build_orbital_potential_mpi
        use calculate_deferred_corrections_interface, only: calculate_deferred_corrections
        use solve_radial_orbital_interface, only: solve_radial_orbital

        ! Module dependencies
        use radial_orbital_orthogonalization, only: orthogonalize_radial_orbitals

        !  Procedure interfaces
        use calculate_lagrange_multipliers_mpi_interface, only: calculate_lagrange_multipliers_mpi

        ! Module dependencies
        use radial_quadrature, only: integrate_radial_grid

        ! Procedure interfaces
        use evaluate_radial_self_consistency_interface, only: evaluate_radial_self_consistency
        use check_orbital_damping_interface, only: check_orbital_damping
        use damp_orbital_update_interface, only: damp_orbital_update
        use orthogonalize_same_kappa_orbitals_interface, only: orthogonalize_same_kappa_orbitals
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: orbital_index
        real(real64), intent(inout) :: maximum_orbital_damping
        logical, intent(in) :: extended_optimal_level
        logical :: sort_by_self_consistency

        ! Local constants
        real(real64), parameter :: method_switch_norm_error_threshold = 2.0e-1_real64
        real(real64), parameter :: method_switch_energy_change_threshold = 5.0e-3_real64
        real(real64), parameter :: iteration_reduction_energy_threshold = 1.0e-4_real64

        ! Local declarations
        integer :: storage_status
        integer :: unused_damping_flag, potential_grid_point_count, orbital_sign_reversal_count, matching_grid_index, &
            & radial_node_count, i, orthogonalization_orbital_count
        integer :: total_direct_coefficients, merged_direct_coefficient_count, gathered_rank_slot, &
            & rank_direct_coefficient_count, rank_coefficient_index
        integer :: direct_displacements(mpi_process_count)
        integer :: matched_direct_coefficient_index, gathered_coefficient_index, merged_coefficient_index
        real(real64) :: reduction_started, attempt_started
        real(real64) :: previous_relative_energy_change, origin_exponent, old_orbital_energy, radial_norm_squared, &
            normalization_factor, relative_energy_change, normalization_error, orbital_damping_factor
        logical :: solve_failed, first
        real(real64), pointer :: gathered_direct_coefficients(:)
        integer, pointer :: gathered_direct_orbital_indices(:),gathered_rank_coefficient_counts(:)

        data unused_damping_flag/ 0/
        data previous_relative_energy_change/ 0.0_real64/
        data first/ .false./

        origin_exponent = orbital_origin_exponents(orbital_index)
        do
            attempt_started = mcp_now()
            old_orbital_energy = orbital_energy_parameters(orbital_index)
            ! Assemble the direct, exchange, and constraint terms for the radial equation.
            potential_grid_point_count = radial_point_count
            call build_orbital_potential_mpi (extended_optimal_level, orbital_index, potential_grid_point_count)
            ! Calculate deferred corrections
            call calculate_deferred_corrections (orbital_index)
            orbital_sign_reversal_count = 0
            ! Gather each rank's direct coefficients and sum contributions with matching orbital indices.
            if (mpi_process_count>1) then
                reduction_started = mcp_now()
                allocate(gathered_rank_coefficient_counts(mpi_process_count), stat=storage_status)
                if (storage_status /= 0) error stop "improve_orbital_mpi: cannot allocate gathered_rank_coefficient_counts"
                call mpi_allgather(direct_coefficient_count, 1, mpi_integer, gathered_rank_coefficient_counts, 1, mpi_integer, &
                    mpi_comm_world, mpi_error_code)
                call mpi_gather_displacements(gathered_rank_coefficient_counts, direct_displacements, total_direct_coefficients)
                if (total_direct_coefficients > 0) then
                    allocate(gathered_direct_orbital_indices(total_direct_coefficients), stat=storage_status)
                    if (storage_status /= 0) error stop "improve_orbital_mpi: cannot allocate gathered_direct_orbital_indices"
                    allocate(gathered_direct_coefficients(total_direct_coefficients), stat=storage_status)
                    if (storage_status /= 0) error stop "improve_orbital_mpi: cannot allocate gathered_direct_coefficients"
                    call mpi_allgatherv(direct_orbital_indices(:direct_coefficient_count), direct_coefficient_count, mpi_integer, &
                        gathered_direct_orbital_indices, gathered_rank_coefficient_counts, direct_displacements, &
                            & mpi_integer, mpi_comm_world, mpi_error_code)
                    call mpi_allgatherv(direct_coefficients(:direct_coefficient_count), direct_coefficient_count, &
                        mpi_double_precision, gathered_direct_coefficients, gathered_rank_coefficient_counts, &
                            & direct_displacements, mpi_double_precision, &
                        mpi_comm_world, mpi_error_code)
                    merged_direct_coefficient_count = 0
                    do gathered_rank_slot = 1, mpi_process_count
                        rank_direct_coefficient_count = gathered_rank_coefficient_counts(gathered_rank_slot)
                        do rank_coefficient_index = 1, rank_direct_coefficient_count
                            matched_direct_coefficient_index = 0
                            gathered_coefficient_index = direct_displacements(gathered_rank_slot) + rank_coefficient_index
                            do merged_coefficient_index = 1, merged_direct_coefficient_count
                                if (gathered_direct_orbital_indices(gathered_coefficient_index) == &
                                    & direct_orbital_indices(merged_coefficient_index)) then
                                    direct_coefficients(merged_coefficient_index) = &
                                        & direct_coefficients(merged_coefficient_index) + &
                                        & gathered_direct_coefficients(gathered_coefficient_index)
                                    matched_direct_coefficient_index = merged_coefficient_index
                                    exit
                                end if
                            end do
                            if (matched_direct_coefficient_index==0) then
                                merged_direct_coefficient_count = merged_direct_coefficient_count + 1
                                if (merged_direct_coefficient_count > direct_coefficient_capacity) then
                                    call reserve_potential_coefficients(direct_orbital_indices, direct_coefficients, &
                                        direct_coefficient_capacity, merged_direct_coefficient_count)
                                end if
                                direct_orbital_indices(merged_direct_coefficient_count) = &
                                    & gathered_direct_orbital_indices(gathered_coefficient_index)
                                direct_coefficients(merged_direct_coefficient_count) = &
                                    & gathered_direct_coefficients(gathered_coefficient_index)
                            end if
                        end do
                    end do
                    ! Preserve the existing radial solver's effective coefficient count.
                    direct_coefficient_count = maxval(gathered_rank_coefficient_counts)
                    if (associated(gathered_direct_orbital_indices)) then
                        deallocate(gathered_direct_orbital_indices)
                    else
                        write(error_unit,'(a)') "improve_orbital_mpi: gathered_direct_orbital_indices is not allocated"
                    end if
                    if (associated(gathered_direct_coefficients)) then
                        deallocate(gathered_direct_coefficients)
                    else
                        write(error_unit,'(a)') "improve_orbital_mpi: gathered_direct_coefficients is not allocated"
                    end if
                end if
                if (associated(gathered_rank_coefficient_counts)) then
                    deallocate(gathered_rank_coefficient_counts)
                else
                    write(error_unit,'(a)') "improve_orbital_mpi: gathered_rank_coefficient_counts is not allocated"
                end if
                call profile_stage("direct_coefficient_reduction",orbital_index,0,reduction_started)
            end if

            call solve_radial_orbital (orbital_index, solve_failed, orbital_sign_reversal_count, matching_grid_index, &
                & radial_node_count)
            ! Upon failure issue message; take corrective action if possible
            if (solve_failed) then
                if (mpi_rank == 0) write (error_unit, '(/," Failure; equation for orbital ",1i2,1a2,&
                    &" could not be solved using method ",1i1)') &
                    orbital_principal_n(orbital_index), orbital_symmetry_labels(orbital_index), &
                        radial_solution_methods(orbital_index)
                if (radial_solution_methods(orbital_index) /= 2) then
                    call profile_stage("radial_failure_retry",orbital_index,0,attempt_started)
                    radial_solution_methods(orbital_index) = 2
                    call orthogonalize_radial_orbitals
                    call calculate_lagrange_multipliers_mpi (extended_optimal_level)
                    cycle
                else
                    if (mpi_rank == 0) write (error_unit, '(/,/," ****** Error in SUBROUTINE improve_orbital_mpi ******"/,&
                        &" Convergence not obtained"/)')
                    error stop
                end if
            end if
            ! Compute norm of radial function
            radial_workspace_a(1) = 0.0_real64
            radial_workspace_a(2:trial_orbital_last_grid_index) = (trial_large_component(2:trial_orbital_last_grid_index)**2+ &
                trial_small_component(2:trial_orbital_last_grid_index)**2)*radial_grid_derivative(2:trial_orbital_last_grid_index)
            integration_last_index = trial_orbital_last_grid_index

            call integrate_radial_grid (radial_norm_squared)

            ! Measure the orbital change using the square root of its occupation as a weight.

            call evaluate_radial_self_consistency (orbital_index)
            ! Normalize
            normalization_factor = 1.0_real64/dsqrt(radial_norm_squared)
            trial_large_origin_parameter = trial_large_origin_parameter*normalization_factor
            trial_large_component(:trial_orbital_last_grid_index) = trial_large_component(:trial_orbital_last_grid_index)* &
                normalization_factor
            trial_small_component(:trial_orbital_last_grid_index) = trial_small_component(:trial_orbital_last_grid_index)* &
                normalization_factor
            ! Check if different method should be used or if improvement
            ! count should be reduced
            relative_energy_change = dabs(1.0_real64 - old_orbital_energy/orbital_energy_parameters(orbital_index))
            if (radial_solution_methods(orbital_index) == 1) then
                normalization_error = dmax1(dabs(1.0_real64 - dsqrt(radial_norm_squared)),dabs(normalization_factor - 1.0_real64))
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
        if (orbital_self_consistency_errors(orbital_index) > working_tolerance) then
            call check_orbital_damping (unused_damping_flag, orbital_index, previous_relative_energy_change, old_orbital_energy)
            orbital_damping_factor = dabs(orbital_damping_factors(orbital_index))
        else
            orbital_damping_factor = 0.0_real64                           ! take the whole new orbital
        end if
        call damp_orbital_update (orbital_index, orbital_sign_reversal_count, orbital_damping_factor)

        ! Orthogonalize all orbitals of the same kappa in the order
        ! fixed, spectroscopic, correlation orbitals. The order of
        ! orbitals in the latter two classes are sorted according
        ! to their self-consistency and energy.

        if (enforce_orbital_orthogonality) then
            orthogonalization_orbital_count = orbital_count
            call orthogonalize_same_kappa_orbitals (orthogonalization_orbital_count, orbital_index, sort_by_self_consistency)
        end if
        ! Print details of iteration
        if (mpi_rank == 0)                                                &
            write (output_unit, &
                '(4x,i2,a2,1x,es16.7e3,1x,i6,6x,es11.3e3,7x,es10.2e3,1x,es10.2e3,1x,f7.3,1x,i19,1x,i15,1x,i14,1x,i12)') &
            orbital_principal_n(orbital_index),orbital_symmetry_labels(orbital_index),orbital_energy_parameters(orbital_index), &
            & radial_solution_methods(orbital_index), &
            & orbitals%origin_parameters(orbital_index),orbital_self_consistency_errors(orbital_index), &
            ! Report the orbital norm error and applied damping factor.
            sqrt(radial_norm_squared)-1, orbital_damping_factor, matching_grid_index, orbitals%last_grid_index(orbital_index), &
            & orbital_sign_reversal_count, radial_node_count
        maximum_orbital_damping = dmax1(maximum_orbital_damping,dabs(orbital_damping_factor))

        return
    end subroutine improve_orbital_mpi
end module improve_orbital_mpi_interface
