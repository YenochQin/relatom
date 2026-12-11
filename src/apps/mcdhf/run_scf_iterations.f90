! Iterate the Hamiltonian solve and radial orbital updates until the SCF stopping criteria are met.
module run_scf_iterations_interface
    use input_error_handling, only: flush_answer_prompt
    implicit none (type, external)

    ! Module interface
    private
    public :: run_scf_iterations
contains

    subroutine run_scf_iterations(extended_optimal_level, output_wavefunction_path)
        ! Module dependencies
        use mixing_file_format, only: close_mixing_stream
        use calculation_file_units, only: mixing_output_unit
        use, intrinsic :: iso_fortran_env, only: real64, error_unit, input_unit, output_unit
        use transition_block_indices, only: level_block_indices
        use calculation_input_defaults, only: nondefault_options_flag
        use atomic_calculation_state, only: working_tolerance, requested_level_indices, selected_level_count, &
            maximum_scf_iterations, orbital_updates_per_scf_iteration, level_average_weights
        use debug_output_settings, only: rmcdhf_debug_flags
        use eigenstate_expansions, only: shifted_eigenvalues, csf_mixing_coefficients
        use fixed_orbital_flags, only: is_orbital_fixed
        use hamiltonian_symmetry_blocks, only: csf_counts_by_block, eigenvector_counts_by_block, &
            highest_selected_level_by_block, symmetry_block_count
        use orbital_lagrange_multipliers, only: lagrange_multiplier_values, lagrange_orbital_pair_labels, lagrange_multiplier_count
        use mcp_file_metadata, only: max_mcp_file_multipole_rank
        use serial_mpi_context, only: mpi_rank
        use symmetry_block_offsets, only: total_csf_count, mixing_coefficient_storage_size, csf_offsets_by_block, &
            eigenvalue_offsets_by_block, mixing_offsets_by_block
        use block_mean_energies, only: mean_energy_by_block
        use orbital_csf_basis, only: csf_count, csf_subshell_occupations, orbital_count
        use scf_orbital_order, only: orbital_update_order
        use scf_iteration_state, only: orbital_self_consistency_errors, direct_coefficient_capacity, &
            exchange_coefficient_capacity, y_potential_coefficient_capacity, direct_coefficients, exchange_coefficients, &
            y_potential_coefficients, direct_orbital_indices, exchange_coefficient_labels, y_potential_coefficient_labels
        use scf_orthogonality_control, only: enforce_orbital_orthogonality

        ! Procedure interfaces
        use solve_hamiltonian_blocks_interface, only: solve_hamiltonian_blocks
        use update_scf_mixing_interface, only: update_scf_mixing
        use calculate_lagrange_multipliers_interface, only: calculate_lagrange_multipliers
        use improve_orbital_interface, only: improve_orbital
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
        integer :: orbital_index, symmetry_block_index, mcp_unit, scf_iteration, orbital_update_index, extra_orbital_update, &
            & least_consistent_orbital
        real(real64) :: weighted_average_energy, previous_weighted_average_energy, maximum_orbital_damping
        logical :: scf_converged, sort_by_self_consistency, first_davidson_solve

        total_csf_count = csf_count

        ! Set the orbital order for Gram-Schmidt orthogonalization.

        if (nondefault_options_flag == 0) then
            sort_by_self_consistency = .false.
        else
            do
                write (output_unit, *) "Orthonomalization order? "
                write (output_unit, *) "     1 -- Update order"
                write (output_unit, *) "     2 -- Self consistency connected"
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

        ! Deallocate storage that will no longer be used

        ! Allocate and fill in auxiliary arrays

        allocate(csf_offsets_by_block(symmetry_block_count), stat=storage_status)
        if (storage_status /= 0) error stop "run_scf_iterations: cannot allocate csf_offsets_by_block"
        allocate(eigenvalue_offsets_by_block(symmetry_block_count), stat=storage_status)
        if (storage_status /= 0) error stop "run_scf_iterations: cannot allocate eigenvalue_offsets_by_block"
        allocate(mixing_offsets_by_block(symmetry_block_count), stat=storage_status)
        if (storage_status /= 0) error stop "run_scf_iterations: cannot allocate mixing_offsets_by_block"
        allocate(mean_energy_by_block(symmetry_block_count), stat=storage_status)
        if (storage_status /= 0) error stop "run_scf_iterations: cannot allocate mean_energy_by_block"

        csf_offsets_by_block(1) = 0
        eigenvalue_offsets_by_block(1) = 0
        mixing_offsets_by_block(1) = 0
        do symmetry_block_index = 2, symmetry_block_count
            csf_offsets_by_block(symmetry_block_index) = csf_offsets_by_block(symmetry_block_index-1) + &
                & csf_counts_by_block(symmetry_block_index - 1)
            eigenvalue_offsets_by_block(symmetry_block_index) = eigenvalue_offsets_by_block(symmetry_block_index-1) + &
                & eigenvector_counts_by_block(symmetry_block_index - 1)
            mixing_offsets_by_block(symmetry_block_index) = mixing_offsets_by_block(symmetry_block_index-1) + &
                & eigenvector_counts_by_block(symmetry_block_index - 1) &
                & *csf_counts_by_block(symmetry_block_index - 1)
        end do

        ! Size of the eigenvector array for all blocks
        mixing_coefficient_storage_size = mixing_offsets_by_block(symmetry_block_count) + &
            & eigenvector_counts_by_block(symmetry_block_count)*csf_counts_by_block(symmetry_block_count)

        if (extended_optimal_level) then
            allocate(shifted_eigenvalues(selected_level_count))
            allocate(csf_mixing_coefficients(mixing_coefficient_storage_size))

        end if

        direct_coefficient_capacity = 0
        exchange_coefficient_capacity = 0
        y_potential_coefficient_capacity = 0

        ! For (E)OL calculations, determine the level energies and
        ! mixing coefficients

        ! Use a fresh Davidson starting basis for the first solve.
        first_davidson_solve = .true.
        if (extended_optimal_level) then
            call solve_hamiltonian_blocks (first_davidson_solve)
            call update_scf_mixing (weighted_average_energy)
        end if
        previous_weighted_average_energy = 0.0
        first_davidson_solve = .false.
        do scf_iteration = 1, maximum_scf_iterations
            if (mpi_rank == 0) write (output_unit, '(/," Iteration number ",1i3,/," --------------------")') scf_iteration

            ! Update the Lagrange multipliers using the current orbital occupations.

            call calculate_lagrange_multipliers (extended_optimal_level)

            ! Improve all orbitals in turn

            maximum_orbital_damping = 0.0
            if (mpi_rank == 0) write (output_unit, '(A8,1X,A16,1X,A6,1X,A16,1X,A16,1X,A10,1X,A7,1X,A19,1X,A15,1X,A14,1X,A12)') &
                "Subshell", "Energy (hartree)", "Method", "Origin parameter", "Self-consistency", "Norm - 1", "Damping", &
                "matching_grid_index", "last_grid_index", "Sign reversals", "Radial nodes"
            do orbital_index = 1, orbital_count
                orbital_update_index = orbital_update_order(orbital_index)
                if (is_orbital_fixed(orbital_update_index)) cycle
                call improve_orbital (extended_optimal_level, orbital_update_index, sort_by_self_consistency, &
                    & maximum_orbital_damping)
            end do
            ! Use extra updates on the least self-consistent varied orbitals.
            do extra_orbital_update = 1, orbital_updates_per_scf_iteration
                call find_least_consistent_orbital (least_consistent_orbital)
                if (least_consistent_orbital == 0) then
                    scf_converged = .true.
                    exit
                else
                    if (orbital_self_consistency_errors(least_consistent_orbital) <= working_tolerance) then
                        scf_converged = .true.
                        exit
                    end if
                end if
                call improve_orbital (extended_optimal_level, least_consistent_orbital, sort_by_self_consistency, &
                    & maximum_orbital_damping)
            end do

            if (extra_orbital_update > orbital_updates_per_scf_iteration) then
                call find_least_consistent_orbital (least_consistent_orbital)

                if (least_consistent_orbital == 0) then
                    scf_converged = .true.
                else
                    if (orbital_self_consistency_errors(least_consistent_orbital) <= working_tolerance) then
                        scf_converged = .true.
                    else
                        scf_converged = .false.
                    end if
                end if

            end if
            if (rmcdhf_debug_flags(24) .and. mpi_rank==0) call print_radial_wavefunction (0)

            ! Orthogonalize after the orbital sweep when per-orbital orthogonality enforcement is disabled.
            if (.not.enforce_orbital_orthogonality) call orthogonalize_radial_orbitals

            ! Write this iteration's radial wavefunctions to the selected output path.

            if (mpi_rank == 0) call write_scf_radial_wavefunctions (output_wavefunction_path)

            if (extended_optimal_level) then
                call solve_hamiltonian_blocks(first_davidson_solve)
                call update_scf_mixing (weighted_average_energy)
            end if
            ! Check the relative change in weighted average energy against the SCF tolerance.
            if (abs((weighted_average_energy - previous_weighted_average_energy)/weighted_average_energy) < &
                & 0.001_real64*working_tolerance) scf_converged = .true.
            previous_weighted_average_energy = weighted_average_energy
            if (.not.scf_converged) cycle
            if (rmcdhf_debug_flags(25) .and. .not.rmcdhf_debug_flags(24) .and. mpi_rank==0) call print_radial_wavefunction (0)
            exit

        end do

        if (scf_iteration > maximum_scf_iterations) then
            if (mpi_rank == 0) write (error_unit, "(A,I0)") &
                "Self-consistent field did not converge within maximum_scf_iterations = ", maximum_scf_iterations
        else if (mpi_rank == 0) then
            write (output_unit, "(2x,a,i0,a)") "Status           Converged after ", scf_iteration, " iterations"
        end if

        do mcp_unit = 31, 32 + max_mcp_file_multipole_rank
            close(mcp_unit)                                ! The MCP coefficient files
        end do

        if (mpi_rank == 0) then
            call close_mixing_stream(mixing_output_unit)
            call finish_summary
        end if
        ! Deallocate storage
        if (associated(level_average_weights)) then
            deallocate(level_average_weights)
        else
            write(error_unit,'(a)') "run_scf_iterations: level_average_weights is not allocated"
        end if

        if (lagrange_multiplier_count > 0) then
            if (associated(lagrange_orbital_pair_labels)) then
                deallocate(lagrange_orbital_pair_labels)
            else
                write(error_unit,'(a)') "run_scf_iterations: lagrange_orbital_pair_labels is not allocated"
            end if
            if (associated(lagrange_multiplier_values)) then
                deallocate(lagrange_multiplier_values)
            else
                write(error_unit,'(a)') "run_scf_iterations: lagrange_multiplier_values is not allocated"
            end if
            deallocate(csf_subshell_occupations)
        end if

        if (direct_coefficient_capacity > 0) then
            if (allocated(direct_coefficients)) then
                deallocate(direct_coefficients)
            else
                write(error_unit,'(a)') "run_scf_iterations: direct_coefficients is not allocated"
            end if
            if (allocated(direct_orbital_indices)) then
                deallocate(direct_orbital_indices)
            else
                write(error_unit,'(a)') "run_scf_iterations: direct_orbital_indices is not allocated"
            end if
        end if

        if (exchange_coefficient_capacity > 0) then
            if (allocated(exchange_coefficients)) then
                deallocate(exchange_coefficients)
            else
                write(error_unit,'(a)') "run_scf_iterations: exchange_coefficients is not allocated"
            end if
            if (allocated(exchange_coefficient_labels)) then
                deallocate(exchange_coefficient_labels)
            else
                write(error_unit,'(a)') "run_scf_iterations: exchange_coefficient_labels is not allocated"
            end if
        end if

        if (y_potential_coefficient_capacity > 0) then
            if (allocated(y_potential_coefficients)) then
                deallocate(y_potential_coefficients)
            else
                write(error_unit,'(a)') "run_scf_iterations: y_potential_coefficients is not allocated"
            end if
            if (allocated(y_potential_coefficient_labels)) then
                deallocate(y_potential_coefficient_labels)
            else
                write(error_unit,'(a)') "run_scf_iterations: y_potential_coefficient_labels is not allocated"
            end if
        end if

        if (extended_optimal_level) then
            deallocate(shifted_eigenvalues)
            deallocate(csf_mixing_coefficients)

            if (associated(highest_selected_level_by_block)) then
                deallocate(highest_selected_level_by_block)
            else
                write(error_unit,'(a)') "run_scf_iterations: highest_selected_level_by_block is not allocated"
            end if
            if (associated(mean_energy_by_block)) then
                deallocate(mean_energy_by_block)
            else
                write(error_unit,'(a)') "run_scf_iterations: mean_energy_by_block is not allocated"
            end if
            if (associated(level_block_indices)) then
                deallocate(level_block_indices)
            else
                write(error_unit,'(a)') "run_scf_iterations: level_block_indices is not allocated"
            end if
            if (allocated(requested_level_indices)) then
                deallocate(requested_level_indices)
            else
                write(error_unit,'(a)') "run_scf_iterations: requested_level_indices is not allocated"
            end if
        end if
        if (associated(csf_offsets_by_block)) then
            deallocate(csf_offsets_by_block)
        else
            write(error_unit,'(a)') "run_scf_iterations: csf_offsets_by_block is not allocated"
        end if
        if (associated(eigenvalue_offsets_by_block)) then
            deallocate(eigenvalue_offsets_by_block)
        else
            write(error_unit,'(a)') "run_scf_iterations: eigenvalue_offsets_by_block is not allocated"
        end if
        if (associated(mixing_offsets_by_block)) then
            deallocate(mixing_offsets_by_block)
        else
            write(error_unit,'(a)') "run_scf_iterations: mixing_offsets_by_block is not allocated"
        end if

        return
    end subroutine run_scf_iterations
end module run_scf_iterations_interface
