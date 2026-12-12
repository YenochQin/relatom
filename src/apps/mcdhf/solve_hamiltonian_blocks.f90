! Assemble and solve Hamiltonian blocks using the current radial orbitals.
module solve_hamiltonian_blocks_interface
    use scf_iteration_output, only: write_average_energy
    implicit none (type, external)

    ! Module interface
    private
    public :: solve_hamiltonian_blocks
contains

    ! Use the dominant CSF to assign ASF symmetry and fix the sign of each eigenvector.
    subroutine solve_hamiltonian_blocks(first_davidson_solve)
        ! Module dependencies
        use mcp_file_metadata, only: mcp_input_units
        use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
        use calculation_file_units, only: mixing_output_unit
        use, intrinsic :: iso_fortran_env, only: real64, int64
        use scf_damping_factors, only: mixing_damping_factors
        use ci_root_phase, only: orient_ci_root
        use atomic_calculation_state, only: requested_level_indices
        use mixing_file_format, only: write_mixing_block
        use debug_output_settings, only: general_debug_flags
        use eigenstate_expansions, only: hamiltonian_energy_shift, shifted_eigenvalues, csf_mixing_coefficients
        use hamiltonian_symmetry_blocks, only: csf_counts_by_block, eigenvector_counts_by_block, symmetry_block_count
        use sparse_hamiltonian_storage, only: stored_matrix_element_count, hamiltonian_values, stored_segment_end_offsets, &
            matrix_partner_indices
        use mcp_file_metadata, only: max_mcp_file_multipole_rank
        use serial_mpi_context, only: mpi_process_count, mpi_rank
        use orbital_csf_basis, only: csf_count
        use symmetry_block_offsets, only: total_csf_count, mixing_coefficient_storage_size, csf_offsets_by_block, &
            eigenvalue_offsets_by_block, mixing_offsets_by_block
        use block_mean_energies, only: mean_energy_by_block

        ! Procedure interfaces
        use assemble_hamiltonian_block_interface, only: assemble_hamiltonian_block
        use diagonalize_hamiltonian_block_interface, only: diagonalize_hamiltonian_block
        use blas_lapack_interfaces, only: dcopy, ddot
        implicit none (type, external)

        ! Arguments
        logical, intent(in) ::  first_davidson_solve

        ! Local declarations
        integer :: storage_status
        integer(int64) :: diagonal_element_index
        integer :: mcp_channel, symmetry_block_index, file_block_index, mixing_component_index, &
            & block_csf_offset, block_eigenvalue_offset, &
            block_mixing_offset, file_csf_count, file_coefficient_count, packed_integral_label, contribution_count, &
                & discarded_sparse_index, csf_index, &
                & level_index, current_mixing_vector_offset, &
            previous_level_index, previous_mixing_vector_offset, rank_local_matrix_element_count
        real(real64), pointer :: mixing_vector_workspace(:)
        real(real64) :: mixing_update_coefficient, discarded_angular_coefficient, current_mixing_fraction, mixing_root_overlap
        character(len=len("Schmidt projection")) :: root_orientation_stage
        logical :: first_hamiltonian_solve
        character :: mcp_record_signature*3

        save first_hamiltonian_solve

        ! Initial values
        data first_hamiltonian_solve/ .true./

        if (mpi_rank == 0) write (output_unit, *)

        ! Keep one workspace for the previous eigenvector estimates.
        ! Save previous estimate of eigenvectors

        if (.not.first_hamiltonian_solve) then
            allocate(mixing_vector_workspace(mixing_coefficient_storage_size), stat=storage_status)
            if (storage_status /= 0) error stop "solve_hamiltonian_blocks: cannot allocate mixing_vector_workspace"
            call dcopy (mixing_coefficient_storage_size, csf_mixing_coefficients, 1, mixing_vector_workspace, 1)
        end if

        ! Rewind the MCP channels before starting the block solve.

        do mcp_channel = 30, 32 + max_mcp_file_multipole_rank
            rewind (mcp_input_units(mcp_channel))
            if (mcp_channel == 30) then
                read (mcp_input_units(mcp_channel))
                read (mcp_input_units(mcp_channel))
                read (mcp_input_units(mcp_channel))
            end if
            read (mcp_input_units(mcp_channel))
            read (mcp_input_units(mcp_channel))
            read (mcp_input_units(mcp_channel))
        end do

        ! Do the job block by block

        do symmetry_block_index = 1, symmetry_block_count

            ! Read the lower-triangular row offsets and partner indices from MCP channel 30.

            read (mcp_input_units(30)) mcp_record_signature, file_block_index, csf_count
            if (file_block_index/=symmetry_block_index .or. csf_count/=csf_counts_by_block(symmetry_block_index)) error stop &
                "solve_hamiltonian_blocks: block index or CSF count mismatch"
            read (mcp_input_units(30)) rank_local_matrix_element_count
            stored_matrix_element_count = int(rank_local_matrix_element_count,kind=int64)
            allocate(matrix_partner_indices(stored_matrix_element_count))
            allocate(stored_segment_end_offsets(0:csf_count))

            stored_segment_end_offsets = 0_int64
            block
                ! The sequential MCP record stores default-integer offsets and partner indices.
                integer, allocatable :: mcp_column_ends(:)
                allocate(mcp_column_ends(size(stored_segment_end_offsets(mpi_rank+1:csf_count:mpi_process_count))))
                read (mcp_input_units(30)) mcp_column_ends, matrix_partner_indices
                stored_segment_end_offsets(mpi_rank+1:csf_count:mpi_process_count) = int(mcp_column_ends, int64)
            end block

            block_csf_offset = csf_offsets_by_block(symmetry_block_index)
            block_eigenvalue_offset = eigenvalue_offsets_by_block(symmetry_block_index)
            block_mixing_offset = mixing_offsets_by_block(symmetry_block_index)

            ! Skip diagonalization for blocks with no requested eigenvalues.

            if (eigenvector_counts_by_block(symmetry_block_index) == 0) then
                do mcp_channel = 31, 32 + max_mcp_file_multipole_rank
                    read (mcp_input_units(mcp_channel)) mcp_record_signature, file_block_index, file_csf_count, &
                        & file_coefficient_count
                    if (file_block_index /= symmetry_block_index) error stop "solve_hamiltonian_blocks: block index mismatch"
                    if (file_csf_count /= csf_count) error stop "solve_hamiltonian_blocks: CSF count mismatch"

                    read (mcp_input_units(mcp_channel)) packed_integral_label, contribution_count
                    do while(packed_integral_label/=0 .or. contribution_count/=0)
                        read (mcp_input_units(mcp_channel)) (discarded_sparse_index,discarded_sparse_index, &
                            & discarded_angular_coefficient,mixing_component_index=1,contribution_count)
                        read (mcp_input_units(mcp_channel)) packed_integral_label, contribution_count
                    end do
                end do

                deallocate(stored_segment_end_offsets, matrix_partner_indices)

                cycle

            end if

            ! Assemble the Hamiltonian before computing the diagonal shift.
            allocate(hamiltonian_values(stored_matrix_element_count))
            hamiltonian_values = 0.0_real64

            call assemble_hamiltonian_block (symmetry_block_index, mpi_rank, mpi_process_count)
            ! Determine average energy
            hamiltonian_energy_shift = 0.0_real64
            do csf_index = mpi_rank + 1, csf_count, mpi_process_count
                hamiltonian_energy_shift = hamiltonian_energy_shift + hamiltonian_values(stored_segment_end_offsets(csf_index))
            end do

            hamiltonian_energy_shift = hamiltonian_energy_shift/csf_count
            mean_energy_by_block(symmetry_block_index) = hamiltonian_energy_shift

            !  Print Hamiltonian matrix and average energy

            if (mpi_rank == 0) call write_average_energy(hamiltonian_energy_shift)

            ! Subtract the average energy from the diagonal elements
            ! to reduce the condition number of the matrix
            do mixing_component_index = mpi_rank + 1, csf_count, mpi_process_count
                diagonal_element_index = stored_segment_end_offsets(mixing_component_index)
                hamiltonian_values(diagonal_element_index) = hamiltonian_values(diagonal_element_index) - hamiltonian_energy_shift
            end do

            ! Compute and store eigenpairs

            call diagonalize_hamiltonian_block (first_davidson_solve, general_debug_flags(3),                      &
                symmetry_block_index, block_csf_offset, block_eigenvalue_offset, block_mixing_offset, total_csf_count)

            ! Damp and Schmidt orthogonalise eigenvectors for OL calculations

            if (.not.first_hamiltonian_solve) then

                do level_index = 1, eigenvector_counts_by_block(symmetry_block_index)

                    current_mixing_vector_offset = (level_index - 1)*csf_count + block_mixing_offset
                    previous_level_index = level_index

                    mixing_update_coefficient = mixing_damping_factors(level_index + block_eigenvalue_offset)
                    if (mixing_update_coefficient == 0.0_real64) cycle

                    current_mixing_fraction = 1.0_real64 - mixing_update_coefficient

                    root_orientation_stage = "damping"
                    ! ...Damp eigenvector and determine the new dominant component
                    do
                        do mixing_component_index = 1, csf_count
                            csf_mixing_coefficients(mixing_component_index+current_mixing_vector_offset) = &
                                & current_mixing_fraction*csf_mixing_coefficients(mixing_component_index+ &
                                & current_mixing_vector_offset) + &
                                & mixing_update_coefficient*mixing_vector_workspace(mixing_component_index+ &
                                & current_mixing_vector_offset)
                        end do
                        call orient_ci_root(csf_mixing_coefficients(current_mixing_vector_offset+ &
                            & 1:current_mixing_vector_offset+csf_count), symmetry_block_index, &
                            requested_level_indices(level_index+block_eigenvalue_offset), root_orientation_stage, normalize=.true.)

                        ! ...Schmidt orthogonalise
                        do
                            previous_level_index = previous_level_index - 1
                            if (previous_level_index < 1) exit
                            previous_mixing_vector_offset = (previous_level_index - 1)*csf_count + block_mixing_offset
                            mixing_root_overlap = ddot(csf_count,csf_mixing_coefficients(current_mixing_vector_offset+ &
                                & 1:current_mixing_vector_offset+(csf_count)),1, &
                                & csf_mixing_coefficients(previous_mixing_vector_offset+ &
                                    & 1:previous_mixing_vector_offset+(csf_count)),1)
                            if (mixing_root_overlap /= 0.0_real64) then
                                current_mixing_fraction = 1.0_real64
                                mixing_update_coefficient = -mixing_root_overlap
                                root_orientation_stage = "Schmidt projection"
                                call dcopy (csf_count, csf_mixing_coefficients(previous_mixing_vector_offset+ &
                                    & 1:previous_mixing_vector_offset+(csf_count)), 1, &
                                    & mixing_vector_workspace(current_mixing_vector_offset + &
                                    & 1:current_mixing_vector_offset+(csf_count)), 1)
                                exit
                            end if
                        end do
                        if (previous_level_index < 1) exit
                    end do
                end do
            end if

            if (mpi_rank == 0) then
                block
                    integer :: selected_root_indices
                    integer(int64) :: block_mixing_vectors
                    selected_root_indices = eigenvector_counts_by_block(symmetry_block_index)
                    block_mixing_vectors = int(csf_count,int64)*selected_root_indices
                    call write_mixing_block(mixing_output_unit, symmetry_block_index, &
                        requested_level_indices(block_eigenvalue_offset+1:block_eigenvalue_offset+selected_root_indices), &
                        hamiltonian_energy_shift + shifted_eigenvalues(block_eigenvalue_offset+ &
                            & 1:block_eigenvalue_offset+selected_root_indices), &
                        csf_mixing_coefficients(block_mixing_offset+1:block_mixing_offset+block_mixing_vectors))
                end block
            end if

            deallocate(hamiltonian_values, stored_segment_end_offsets, matrix_partner_indices)

        end do
        ! Deallocate the temporary storage
        if (.not.first_hamiltonian_solve) then
            if (associated(mixing_vector_workspace)) then
                deallocate(mixing_vector_workspace)
            else
                write(error_unit,'(a)') "solve_hamiltonian_blocks: mixing_vector_workspace is not allocated"
            end if
        else
            first_hamiltonian_solve = .false.
        end if

        return
    end subroutine solve_hamiltonian_blocks
end module solve_hamiltonian_blocks_interface
