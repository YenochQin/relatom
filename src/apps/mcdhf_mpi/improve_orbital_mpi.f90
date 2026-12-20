! Coordinate an orbital update using potentials assembled across MPI ranks.
module improve_orbital_mpi_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: improve_orbital_mpi, merge_direct_coefficients
contains

    subroutine improve_orbital_mpi (extended_optimal_level, orbital_index, sort_by_self_consistency, &
        maximum_orbital_damping,trace)
        ! Module dependencies
        use scf_iteration_output, only: write_orbital_update
        use, intrinsic :: iso_fortran_env, only: real64, error_unit
        use rmcdhf_mcp_io, only: mcp_now, profile_stage
        use scf_policy, only: fixed_weight, detailed_scf
        use scf_diagnostics, only: sweep_trace
        use scf_damping_factors, only: orbital_damping_factors
        use atomic_calculation_state, only: working_tolerance, orbital_updates_per_scf_iteration
        use radial_grid_state, only: radial_point_count
        use radial_dirac_workspace, only: trial_orbital_last_grid_index, trial_large_component, trial_large_origin_parameter, &
            trial_small_component
        use mpi_state, only: mpi_rank
        use orbital_csf_basis, only: orbital_count, orbital_energy_parameters, orbital_origin_exponents, orbital_principal_n, &
            orbital_symmetry_labels
        use scf_orthogonality_control, only: enforce_orbital_orthogonality
        use scf_iteration_state, only: radial_solution_methods, orbital_self_consistency_errors
        use radial_wavefunctions, only: orbitals => current_radial_orbitals

        ! Procedure interfaces
        use build_orbital_potential_mpi_interface, only: build_orbital_potential_mpi
        use calculate_deferred_corrections_interface, only: calculate_deferred_corrections
        use radial_trial_control, only: solve_scf_trial, align_damped_trial
        use mpi_io_errors, only: abort_input_mpi

        ! Module dependencies
        use radial_orbital_orthogonalization, only: orthogonalize_radial_orbitals

        !  Procedure interfaces
        use calculate_lagrange_multipliers_mpi_interface, only: calculate_lagrange_multipliers_mpi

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
        real(real64), intent(inout) :: maximum_orbital_damping
        logical, intent(in) :: extended_optimal_level
        logical :: sort_by_self_consistency

        ! Local constants
        real(real64), parameter :: method_switch_norm_error_threshold = 2.0e-1_real64
        real(real64), parameter :: method_switch_energy_change_threshold = 5.0e-3_real64
        real(real64), parameter :: iteration_reduction_energy_threshold = 1.0e-4_real64

        ! Local declarations
        integer :: potential_grid_point_count, orbital_sign_reversal_count, matching_grid_index, &
            & radial_node_count, i, orthogonalization_orbital_count
        real(real64) :: attempt_started
        real(real64) :: origin_exponent, old_orbital_energy, radial_norm_squared, &
            normalization_factor, relative_energy_change, normalization_error, orbital_damping_factor
        logical :: solve_failed, recording
        recording = detailed_scf .and. mpi_rank==0
        if (recording) call trace%begin_update(orbital_index)
        origin_exponent = orbital_origin_exponents(orbital_index)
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
                radial_node_count,mpi_rank == 0,radial_norm_squared,sync_radial_decision)
            ! Upon failure issue message; take corrective action if possible
            if (solve_failed) then
                if (recording) write(*,'(4(a,i0))') "SCF failed iter=",trace%iteration," update=",trace%update, &
                    " attempt=",trace%attempt," index=",orbital_index
                if (mpi_rank == 0) write (error_unit, '(/," Failure; equation for orbital ",1i2,1a2,&
                    &" could not be solved using method ",1i1)') &
                    orbital_principal_n(orbital_index), orbital_symmetry_labels(orbital_index), &
                        radial_solution_methods(orbital_index)
                if (radial_solution_methods(orbital_index) >= 3) then
                    call abort_input_mpi()
                    error stop "Invalid correlation orbital trial"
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
            mpi_rank == 0,sync_radial_decision)
        call damp_orbital_update(orbital_index,orbital_sign_reversal_count,orbital_damping_factor,abort_input_mpi, &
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
    end subroutine improve_orbital_mpi

    ! The origin expansion uses the same rank-ordered direct terms in
    ! production and in a frozen-state trial.
    subroutine merge_direct_coefficients(orbital_index,recording)
        use iso_fortran_env, only: real64,error_unit
        use rmcdhf_mcp_io, only: mcp_now,profile_stage
        use mpi_element_counts, only: mpi_gather_displacements
        use scf_iteration_state, only: reserve_potential_coefficients,direct_coefficient_count, &
            direct_coefficient_capacity,direct_coefficients,direct_orbital_indices
        use mpi_state, only: mpi_allgather, mpi_allgatherv, mpi_comm_world, mpi_double_precision, mpi_error_code, &
            mpi_integer, mpi_process_count
        implicit none (type, external)
        integer, intent(in) :: orbital_index
        logical, intent(in) :: recording
        integer :: storage_status
        real(real64) :: reduction_started
        integer :: total_direct_coefficients, merged_direct_coefficient_count, gathered_rank_slot, &
            & rank_direct_coefficient_count, rank_coefficient_index
        integer :: direct_displacements(mpi_process_count)
        integer :: matched_direct_coefficient_index, gathered_coefficient_index, merged_coefficient_index
        real(real64), pointer :: gathered_direct_coefficients(:)
        integer, pointer :: gathered_direct_orbital_indices(:),gathered_rank_coefficient_counts(:)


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
                if (recording) write(*,'(3(a,i0),a,*(1x,i0))') "SCF direct index=",orbital_index, &
                    " unique=",merged_direct_coefficient_count," effective=",direct_coefficient_count, &
                    " rank_counts=",gathered_rank_coefficient_counts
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

    end subroutine

    subroutine sync_radial_decision(flag,root_only)
        use mpi_state, only: mpi_bcast, mpi_allreduce, mpi_comm_world, mpi_logical, mpi_lor, mpi_in_place, mpi_success
        use mpi_io_errors, only: abort_input_mpi
        logical, intent(inout) :: flag
        logical, intent(in) :: root_only
        integer :: status

        if (root_only) then
            call mpi_bcast(flag,1,mpi_logical,0,mpi_comm_world,status)
        else
            call mpi_allreduce(mpi_in_place,flag,1,mpi_logical,mpi_lor,mpi_comm_world,status)
        end if
        if (status /= mpi_success) call abort_input_mpi()
    end subroutine sync_radial_decision
end module improve_orbital_mpi_interface
