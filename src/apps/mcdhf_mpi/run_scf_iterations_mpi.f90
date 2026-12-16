! Coordinate the distributed Hamiltonian solve and successive orbital updates.
module run_scf_iterations_mpi_interface
    use scf_iteration_output, only: write_orbital_heading, write_iteration_heading
    use input_error_handling, only: flush_answer_prompt
    implicit none (type, external)

    ! Module interface
    private
    public :: run_scf_iterations_mpi
contains

    subroutine run_scf_iterations_mpi(extended_optimal_level, output_wavefunction_path)
        ! Module dependencies
        use scf_stopping, only: scf_energy_test, energy_passed, energy_disabled, valid_scf_tolerance, write_scf_stop
        use solver_dimensions, only: block_offsets
        use mixing_file_format, only: close_mixing_stream
        use mpi_io_errors, only: abort_input_mpi, fail_input_io_mpi
        use calculation_file_units, only: mixing_output_unit
        use, intrinsic :: iso_fortran_env, only: real64, error_unit, input_unit, output_unit
        use calculation_input_defaults, only: nondefault_options_flag
        use atomic_calculation_state, only: working_tolerance, selected_level_count, &
            maximum_scf_iterations, orbital_updates_per_scf_iteration, level_average_weights
        use debug_output_settings, only: rmcdhf_debug_flags
        use eigenstate_expansions, only: shifted_eigenvalues, csf_mixing_coefficients
        use fixed_orbital_flags, only: is_orbital_fixed
        use hamiltonian_symmetry_blocks, only: csf_counts_by_block, eigenvector_counts_by_block, &
            symmetry_block_count
        use orbital_lagrange_multipliers, only: lagrange_multiplier_values, lagrange_orbital_pair_labels, lagrange_multiplier_count
        use mcp_density_contractions, only: release_contractions, begin_density_epoch
        use rmcdhf_mcp_io, only: mcp_now, profile_stage
        use mpi_state, only: mpi_bcast, mpi_comm_world, mpi_error_code, mpi_logical, mpi_rank
        use symmetry_block_offsets, only: total_csf_count, mixing_coefficient_storage_size, csf_offsets_by_block, &
            eigenvalue_offsets_by_block, mixing_offsets_by_block
        use block_mean_energies, only: mean_energy_by_block
        use orbital_csf_basis, only: csf_count, orbital_count
        use mpi_shared_csf_descriptors, only: release_shared_csf
        use scf_orbital_order, only: orbital_update_order
        use scf_iteration_state, only: reset_scf_history, release_eol_selection
        use scf_iteration_state, only: orbital_self_consistency_errors, direct_coefficient_capacity, &
            exchange_coefficient_capacity, y_potential_coefficient_capacity, direct_coefficients, exchange_coefficients, &
            y_potential_coefficients, direct_orbital_indices, exchange_coefficient_labels, y_potential_coefficient_labels
        use level_symmetry_metadata, only: level_parity_signs, level_two_j_plus_one
        use scf_orthogonality_control, only: enforce_orbital_orthogonality

        ! Procedure interfaces
        use solve_hamiltonian_blocks_mpi_interface, only: solve_hamiltonian_blocks_mpi
        use update_scf_mixing_mpi_interface, only: update_scf_mixing_mpi
        use calculate_lagrange_multipliers_mpi_interface, only: calculate_lagrange_multipliers_mpi
        use improve_orbital_mpi_interface, only: improve_orbital_mpi
        use find_least_consistent_orbital_interface, only: find_least_consistent_orbital
        use print_radial_wavefunction_interface, only: print_radial_wavefunction

        ! Module dependencies
        use radial_orbital_orthogonalization, only: orthogonalize_radial_orbitals

        ! Procedure interfaces
        use write_scf_radial_wavefunctions_interface, only: write_scf_radial_wavefunctions
        use finish_summary_interface, only: finish_summary
        implicit none (type, external)

        ! Arguments
        logical, intent(in) :: extended_optimal_level
        character  :: output_wavefunction_path*(*)

        ! Local declarations
        integer :: storage_status
        integer :: orbital_index, invalid_block, scf_iteration, orbital_update_index, extra_orbital_update, &
            & least_consistent_orbital
        real(real64) :: iteration_started, orbital_started
        real(real64) :: weighted_average_energy, previous_weighted_average_energy, maximum_orbital_damping
        integer :: energy_status, extra_updates
        logical :: orbital_passed, sort_by_self_consistency, first_davidson_solve
        ! Use a fresh Davidson starting basis for the first solve.
        call agree_scf_action(merge(0,-1,valid_scf_tolerance(working_tolerance)), 0, "tolerance")
        call reset_scf_history()
        first_davidson_solve = .true.

        total_csf_count = csf_count

        ! Set the orbital order for Gram-Schmidt orthogonalization.

        if (nondefault_options_flag == 0) then
            sort_by_self_consistency = .false.
        else
            if (mpi_rank == 0) then
                do
                    write (output_unit, *) "Orthonormalization order?"
                    write (output_unit, *) "     1 -- Update order"
                    write (output_unit, *) "     2 -- Order by self-consistency"
                    call flush_answer_prompt()
                    read (input_unit, *) orbital_index
                    write (output_unit, "(a)") ""
                    if (orbital_index == 1) then
                        sort_by_self_consistency = .false.
                    else if (orbital_index == 2) then
                        sort_by_self_consistency = .true.
                    else
                        write (error_unit, *) "Input is wrong, redo..."
                        cycle
                    end if
                    exit
                end do
            end if
            call mpi_bcast (sort_by_self_consistency, 1, mpi_logical, 0, mpi_comm_world, mpi_error_code)
        end if

        ! Deallocate storage that will no longer be used

        ! Allocate and fill in auxiliary arrays

        allocate(csf_offsets_by_block(symmetry_block_count), stat=storage_status)
        if (storage_status /= 0) error stop "run_scf_iterations_mpi: cannot allocate csf_offsets_by_block"
        allocate(eigenvalue_offsets_by_block(symmetry_block_count), stat=storage_status)
        if (storage_status /= 0) error stop "run_scf_iterations_mpi: cannot allocate eigenvalue_offsets_by_block"
        allocate(mixing_offsets_by_block(symmetry_block_count), stat=storage_status)
        if (storage_status /= 0) error stop "run_scf_iterations_mpi: cannot allocate mixing_offsets_by_block"
        allocate(mean_energy_by_block(symmetry_block_count), stat=storage_status)
        if (storage_status /= 0) error stop "run_scf_iterations_mpi: cannot allocate mean_energy_by_block"

        call block_offsets(csf_counts_by_block(1:symmetry_block_count), eigenvector_counts_by_block, &
            mixing_coefficient_storage_size, invalid_block, csf_offsets_by_block, eigenvalue_offsets_by_block, &
            mixing_offsets_by_block)
        if (invalid_block < 0) call fail_input_io_mpi(0,-1,"MCDHF block count mismatch for mixing offsets")
        if (invalid_block > 0) call fail_input_io_mpi(0,-1,"Invalid MCDHF mixing offsets")

        if (extended_optimal_level) then
            allocate(shifted_eigenvalues(selected_level_count))
            allocate(csf_mixing_coefficients(mixing_coefficient_storage_size))
            allocate(level_two_j_plus_one(selected_level_count), stat=storage_status)
            if (storage_status /= 0) error stop "run_scf_iterations_mpi: cannot allocate level_two_j_plus_one"
            allocate(level_parity_signs(selected_level_count), stat=storage_status)
            if (storage_status /= 0) error stop "run_scf_iterations_mpi: cannot allocate level_parity_signs"
        end if

        direct_coefficient_capacity = 64
        exchange_coefficient_capacity = 64
        y_potential_coefficient_capacity = 64
        ! Initialize potential workspaces on every rank.
        allocate(direct_orbital_indices(direct_coefficient_capacity), stat=storage_status)
        if (storage_status /= 0) error stop "run_scf_iterations_mpi: cannot allocate direct_orbital_indices"
        allocate(direct_coefficients(direct_coefficient_capacity), stat=storage_status)
        if (storage_status /= 0) error stop "run_scf_iterations_mpi: cannot allocate direct_coefficients"
        allocate(exchange_coefficient_labels(exchange_coefficient_capacity), stat=storage_status)
        if (storage_status /= 0) error stop "run_scf_iterations_mpi: cannot allocate exchange_coefficient_labels"
        allocate(exchange_coefficients(exchange_coefficient_capacity), stat=storage_status)
        if (storage_status /= 0) error stop "run_scf_iterations_mpi: cannot allocate exchange_coefficients"
        allocate(y_potential_coefficient_labels(y_potential_coefficient_capacity), stat=storage_status)
        if (storage_status /= 0) error stop "run_scf_iterations_mpi: cannot allocate y_potential_coefficient_labels"
        allocate(y_potential_coefficients(y_potential_coefficient_capacity), stat=storage_status)
        if (storage_status /= 0) error stop "run_scf_iterations_mpi: cannot allocate y_potential_coefficients"

        ! For (E)OL calculations, determine the level energies and
        ! mixing coefficients

        ! Use a fresh Davidson starting basis for the first solve.
        previous_weighted_average_energy = 0.0_real64
        energy_status = energy_disabled
        if (extended_optimal_level) then
            call solve_hamiltonian_blocks_mpi (first_davidson_solve)
            call update_scf_mixing_mpi (weighted_average_energy)
            energy_status = scf_energy_test(0, weighted_average_energy, previous_weighted_average_energy, working_tolerance)
            call agree_scf_action(energy_status, 0, "energy")
        else
            call begin_density_epoch()
        end if
        first_davidson_solve = .false.
        do scf_iteration = 1, maximum_scf_iterations
            iteration_started = mcp_now()
            if (mpi_rank == 0) call write_iteration_heading(scf_iteration)

            ! Update the Lagrange multipliers using the current orbital occupations.

            call calculate_lagrange_multipliers_mpi (extended_optimal_level)

            ! Improve all orbitals in turn

            maximum_orbital_damping = 0.0_real64
            if (mpi_rank == 0) call write_orbital_heading()
            do orbital_index = 1, orbital_count
                orbital_update_index = orbital_update_order(orbital_index)
                if (is_orbital_fixed(orbital_update_index)) cycle
                orbital_started = mcp_now()
                call improve_orbital_mpi (extended_optimal_level, orbital_update_index, sort_by_self_consistency, &
                    & maximum_orbital_damping)
                call profile_stage("orbital_update",orbital_update_index,0,orbital_started)
            end do
            ! An improvement may reduce the next sweep's budget. Keep this sweep's bound fixed.
            extra_updates = max(0,orbital_updates_per_scf_iteration)
            call agree_scf_action(extra_updates, scf_iteration, "update-count")
            do extra_orbital_update = 0, extra_updates
                call find_least_consistent_orbital(least_consistent_orbital)
                if (least_consistent_orbital > 0) then
                    if (orbital_self_consistency_errors(least_consistent_orbital) <= working_tolerance) &
                        least_consistent_orbital = 0
                end if
                ! With no update left only the pass/fail decision must agree.
                if (extra_orbital_update == extra_updates) least_consistent_orbital = min(1,least_consistent_orbital)
                call agree_scf_action(least_consistent_orbital, scf_iteration, "orbital")
                orbital_passed = least_consistent_orbital == 0
                if (orbital_passed .or. extra_orbital_update == extra_updates) exit
                orbital_started = mcp_now()
                call improve_orbital_mpi (extended_optimal_level, least_consistent_orbital, sort_by_self_consistency, &
                    & maximum_orbital_damping)
                call profile_stage("extra_orbital_update",least_consistent_orbital,0,orbital_started)
            end do
            if (rmcdhf_debug_flags(24) .and. mpi_rank==0) call print_radial_wavefunction (0)

            ! Orthogonalize after the orbital sweep when per-orbital orthogonality enforcement is disabled.
            if (.not.enforce_orbital_orthogonality) call orthogonalize_radial_orbitals

            ! Write this iteration's radial wavefunctions to the selected output path.

            if (mpi_rank == 0) call write_scf_radial_wavefunctions (output_wavefunction_path)

            if (extended_optimal_level) then
                call release_contractions()
                call solve_hamiltonian_blocks_mpi(first_davidson_solve)
                call update_scf_mixing_mpi (weighted_average_energy)
                energy_status = scf_energy_test(scf_iteration, weighted_average_energy, &
                    previous_weighted_average_energy, working_tolerance)
                call agree_scf_action(energy_status, scf_iteration, "energy")
                previous_weighted_average_energy = weighted_average_energy
            end if
            if (mpi_rank == 0 .and. (orbital_passed .or. energy_status == energy_passed .or. &
                scf_iteration == maximum_scf_iterations)) then
                call write_scf_stop(scf_iteration, is_orbital_fixed(:orbital_count), &
                    orbital_self_consistency_errors(:orbital_count), working_tolerance, orbital_passed, energy_status)
            end if
            call profile_stage("scf_iteration",0,0,iteration_started)
            if (.not. orbital_passed .and. energy_status /= energy_passed) cycle
            if (rmcdhf_debug_flags(25) .and. .not.rmcdhf_debug_flags(24) .and. mpi_rank==0) call print_radial_wavefunction (0)
            exit

        end do

        call release_contractions()
        if (scf_iteration > maximum_scf_iterations) then
            if (mpi_rank == 0) write (error_unit, "(A,I0)") &
                "Self-consistent field did not converge within maximum_scf_iterations = ", maximum_scf_iterations
        else if (mpi_rank == 0) then
            write (output_unit, "(2x,a,i0,a)") "Status           Converged after ", scf_iteration, " iterations"
        end if

        if (mpi_rank == 0) then
            call close_mixing_stream(mixing_output_unit, abort_input_mpi)
        end if
        if (mpi_rank == 0) call finish_summary
        ! Deallocate storage
        if (associated(level_average_weights)) then
            deallocate(level_average_weights)
        else
            write(error_unit,'(a)') "run_scf_iterations_mpi: level_average_weights is not allocated"
        end if

        if (lagrange_multiplier_count > 0) then
            if (associated(lagrange_orbital_pair_labels)) then
                deallocate(lagrange_orbital_pair_labels)
            else
                write(error_unit,'(a)') "run_scf_iterations_mpi: lagrange_orbital_pair_labels is not allocated"
            end if
            if (associated(lagrange_multiplier_values)) then
                deallocate(lagrange_multiplier_values)
            else
                write(error_unit,'(a)') "run_scf_iterations_mpi: lagrange_multiplier_values is not allocated"
            end if
        end if
        call release_shared_csf()

        if (direct_coefficient_capacity > 0) then
            if (allocated(direct_coefficients)) then
                deallocate(direct_coefficients)
            else
                write(error_unit,'(a)') "run_scf_iterations_mpi: direct_coefficients is not allocated"
            end if
            if (allocated(direct_orbital_indices)) then
                deallocate(direct_orbital_indices)
            else
                write(error_unit,'(a)') "run_scf_iterations_mpi: direct_orbital_indices is not allocated"
            end if
            direct_coefficient_capacity = 0
        end if

        if (exchange_coefficient_capacity > 0) then
            if (allocated(exchange_coefficients)) then
                deallocate(exchange_coefficients)
            else
                write(error_unit,'(a)') "run_scf_iterations_mpi: exchange_coefficients is not allocated"
            end if
            if (allocated(exchange_coefficient_labels)) then
                deallocate(exchange_coefficient_labels)
            else
                write(error_unit,'(a)') "run_scf_iterations_mpi: exchange_coefficient_labels is not allocated"
            end if
            exchange_coefficient_capacity = 0
        end if

        if (y_potential_coefficient_capacity > 0) then
            if (allocated(y_potential_coefficients)) then
                deallocate(y_potential_coefficients)
            else
                write(error_unit,'(a)') "run_scf_iterations_mpi: y_potential_coefficients is not allocated"
            end if
            if (allocated(y_potential_coefficient_labels)) then
                deallocate(y_potential_coefficient_labels)
            else
                write(error_unit,'(a)') "run_scf_iterations_mpi: y_potential_coefficient_labels is not allocated"
            end if
            y_potential_coefficient_capacity = 0
        end if

        if (extended_optimal_level) then
            deallocate(shifted_eigenvalues)
            deallocate(csf_mixing_coefficients)
            if (associated(level_two_j_plus_one)) then
                deallocate(level_two_j_plus_one)
            else
                write(error_unit,'(a)') "run_scf_iterations_mpi: level_two_j_plus_one is not allocated"
            end if
            if (associated(level_parity_signs)) then
                deallocate(level_parity_signs)
            else
                write(error_unit,'(a)') "run_scf_iterations_mpi: level_parity_signs is not allocated"
            end if
            call release_eol_selection()
            if (associated(mean_energy_by_block)) then
                deallocate(mean_energy_by_block)
            else
                write(error_unit,'(a)') "run_scf_iterations_mpi: mean_energy_by_block is not allocated"
            end if
        end if
        if (associated(csf_offsets_by_block)) then
            deallocate(csf_offsets_by_block)
        else
            write(error_unit,'(a)') "run_scf_iterations_mpi: csf_offsets_by_block is not allocated"
        end if
        if (associated(eigenvalue_offsets_by_block)) then
            deallocate(eigenvalue_offsets_by_block)
        else
            write(error_unit,'(a)') "run_scf_iterations_mpi: eigenvalue_offsets_by_block is not allocated"
        end if
        if (associated(mixing_offsets_by_block)) then
            deallocate(mixing_offsets_by_block)
        else
            write(error_unit,'(a)') "run_scf_iterations_mpi: mixing_offsets_by_block is not allocated"
        end if

        return
    end subroutine run_scf_iterations_mpi

    ! Check both extrema in a single collective before changing the sequence of MPI calls.
    subroutine agree_scf_action(action, iteration, stage)
        use, intrinsic :: iso_fortran_env, only: error_unit
        use mpi_state, only: mpi_rank, mpi_allreduce, mpi_min, mpi_integer, mpi_comm_world, mpi_success, mpi_barrier
        use mpi_io_errors, only: abort_input_mpi
        integer, intent(in) :: action, iteration
        character(*), intent(in) :: stage
        integer :: bounds(2), status

        call mpi_allreduce([action,-action],bounds,2,mpi_integer,mpi_min,mpi_comm_world,status)
        if (status /= mpi_success) call abort_input_mpi()
        if (bounds(1) >= 0 .and. bounds(1) == -bounds(2)) return
        if (mpi_rank == 0) then
            if (bounds(1) < 0) then
                write(error_unit,'(3a,i0)') "SCF stop reason=invalid-",stage," iteration=",iteration
            else
                write(error_unit,'(3a,i0)') "SCF stop reason=inconsistent-",stage," iteration=",iteration
            end if
            flush(error_unit)
        end if
        ! Let rank zero finish the diagnostic before any worker aborts.
        call mpi_barrier(mpi_comm_world,status)
        call abort_input_mpi()
    end subroutine agree_scf_action
end module run_scf_iterations_mpi_interface
