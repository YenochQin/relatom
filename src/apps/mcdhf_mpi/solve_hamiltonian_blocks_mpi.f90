! Distribute Hamiltonian assembly and solve the requested symmetry blocks.
module solve_hamiltonian_blocks_mpi_interface
    use scf_iteration_output, only: write_average_energy
    implicit none (type, external)

    ! Module interface
    private
    public :: solve_hamiltonian_blocks_mpi
contains

    ! Use the dominant CSF to assign ASF symmetry and fix the sign of each eigenvector.
    subroutine solve_hamiltonian_blocks_mpi(first_davidson_solve)
        use scf_iteration_state, only: first_hamiltonian_solve
        ! Module dependencies
        use mpi_mcp_calculation_input, only: indexed_input
        use rmcdhf_mcp_io, only: read_sparse, profile_indexed_matrix_skip, mcp_now, profile_stage, verification_enabled, log_bits
        use mcp_density_contractions, only: record_solver_workspace
        use, intrinsic :: iso_fortran_env, only: output_unit
        use calculation_file_units, only: mixing_output_unit
        use, intrinsic :: iso_fortran_env, only: real64, int64
        use scf_damping_factors, only: mixing_damping_factors
        use ci_root_phase, only: orient_ci_root
        use atomic_calculation_state, only: requested_level_indices
        use mixing_file_format, only: write_mixing_block
        use mpi_io_errors, only: abort_input_mpi, fail_input_io_mpi
        use mpi_davidson_checks, only: broadcast_values, check_mpi
        use debug_output_settings, only: general_debug_flags
        use eigenstate_expansions, only: hamiltonian_energy_shift, shifted_eigenvalues, csf_mixing_coefficients
        use hamiltonian_symmetry_blocks, only: csf_counts_by_block, eigenvector_counts_by_block, symmetry_block_count, &
            highest_selected_level_by_block
        use sparse_hamiltonian_storage, only: stored_matrix_element_count, hamiltonian_values, stored_segment_end_offsets, &
            matrix_partner_indices
        use mpi_state, only: mpi_allreduce, mpi_barrier, mpi_comm_world, mpi_double_precision, mpi_error_code, &
            mpi_process_count, mpi_rank, mpi_sum
        use orbital_csf_basis, only: csf_count
        use symmetry_block_offsets, only: total_csf_count, mixing_coefficient_storage_size, csf_offsets_by_block, &
            eigenvalue_offsets_by_block, mixing_offsets_by_block
        use block_mean_energies, only: mean_energy_by_block

        ! Procedure interfaces
        use assemble_hamiltonian_block_interface, only: assemble_hamiltonian_block
        use diagonalize_hamiltonian_block_mpi_interface, only: diagonalize_hamiltonian_block_mpi
        use blas_lapack_interfaces, only: dcopy, ddot
        implicit none (type, external)

        ! Arguments
        logical, intent(in) ::  first_davidson_solve

        ! Local declarations
        integer :: storage_status
        integer(int64) :: diagonal_element_index
        integer :: symmetry_block_index, mixing_component_index, &
            block_csf_offset, block_eigenvalue_offset, block_mixing_offset, csf_index, level_index, current_mixing_vector_offset, &
            previous_level_index, previous_mixing_vector_offset
        integer(int64) :: matrix_entry
        integer, allocatable :: mcp_column_ends(:)
        real(real64), pointer :: mixing_vector_workspace(:)
        real(real64) :: mixing_update_coefficient, global_diagonal_sum, current_mixing_fraction, mixing_root_overlap, &
            & hamiltonian_stage_start_time
        character(len=len("Schmidt projection")) :: root_orientation_stage

        if (mpi_rank == 0) write (output_unit, *)

        ! Keep one workspace for the previous eigenvector estimates.
        ! Save previous estimate of eigenvectors

        if (mpi_rank == 0 .and. .not.first_hamiltonian_solve) then
            allocate(mixing_vector_workspace(mixing_coefficient_storage_size), stat=storage_status)
            if (storage_status /= 0) call fail_input_io_mpi(storage_status,-1,"MCDHF mixing workspace")
            call dcopy (mixing_coefficient_storage_size, csf_mixing_coefficients, 1, mixing_vector_workspace, 1)
        end if

        ! Rewind the MCP channels before starting the block solve.

        ! Do the job block by block

        do symmetry_block_index = 1, symmetry_block_count

            hamiltonian_stage_start_time = mcp_now()
            csf_count = csf_counts_by_block(symmetry_block_index)
            if (eigenvector_counts_by_block(symmetry_block_index) == 0) then
                call profile_indexed_matrix_skip(symmetry_block_index)
                call profile_stage("matrix_skipped",0,symmetry_block_index,hamiltonian_stage_start_time)
                cycle
            end if

            stored_matrix_element_count = indexed_input%row_counts(symmetry_block_index)
            allocate(matrix_partner_indices(stored_matrix_element_count),stored_segment_end_offsets(0:csf_count), &
                mcp_column_ends(0:indexed_input%column_counts(symmetry_block_index)),stat=storage_status)
            if (storage_status /= 0) call fail_input_io_mpi(storage_status,-1,"MCDHF sparse offsets")
            stored_segment_end_offsets = 0_int64
            mcp_column_ends(0) = 0
            call read_sparse(symmetry_block_index, mcp_column_ends(1:), matrix_partner_indices, "matrix")
            stored_segment_end_offsets(mpi_rank+1:csf_count:mpi_process_count) = int(mcp_column_ends(1:), int64)

            block_csf_offset = csf_offsets_by_block(symmetry_block_index)
            block_eigenvalue_offset = eigenvalue_offsets_by_block(symmetry_block_index)
            block_mixing_offset = mixing_offsets_by_block(symmetry_block_index)

            allocate(hamiltonian_values(stored_matrix_element_count),stat=storage_status)
            if (storage_status /= 0) call fail_input_io_mpi(storage_status,-1,"MCDHF Hamiltonian allocation")
            hamiltonian_values = 0.0_real64
            call record_solver_workspace(csf_count,stored_matrix_element_count, &
                highest_selected_level_by_block(symmetry_block_index),mixing_coefficient_storage_size)
            call assemble_hamiltonian_block (symmetry_block_index, mpi_rank, mpi_process_count, mcp_column_ends)
            deallocate(mcp_column_ends)
            if (verification_enabled) then
                do matrix_entry = 1, stored_matrix_element_count
                    call log_bits("H",0,symmetry_block_index,0,matrix_entry,hamiltonian_values(matrix_entry))
                end do
            end if
            call profile_stage("matrix_assembly",0,symmetry_block_index,hamiltonian_stage_start_time)
            ! Determine average energy
            hamiltonian_energy_shift = 0.0_real64
            do csf_index = mpi_rank + 1, csf_count, mpi_process_count
                hamiltonian_energy_shift = hamiltonian_energy_shift + hamiltonian_values(stored_segment_end_offsets(csf_index))
            end do
            hamiltonian_stage_start_time = mcp_now()
            call mpi_barrier(mpi_comm_world,mpi_error_code)
            call check_mpi(mpi_error_code,"MCDHF assembly barrier")
            call profile_stage("matrix_barrier",0,symmetry_block_index,hamiltonian_stage_start_time)
            hamiltonian_stage_start_time = mcp_now()
            call mpi_allreduce (hamiltonian_energy_shift,global_diagonal_sum,1,mpi_double_precision,mpi_sum,  &
                mpi_comm_world,mpi_error_code)
            call check_mpi(mpi_error_code,"MCDHF average energy")
            call profile_stage("matrix_reduction",0,symmetry_block_index,hamiltonian_stage_start_time)
            hamiltonian_energy_shift = global_diagonal_sum / csf_count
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
            call diagonalize_hamiltonian_block_mpi (first_davidson_solve, general_debug_flags(3),                      &
                symmetry_block_index, block_csf_offset, block_eigenvalue_offset, block_mixing_offset, total_csf_count)

            ! Damp and Schmidt orthogonalise eigenvectors for OL calculations

            if (mpi_rank == 0 .and. .not.first_hamiltonian_solve) then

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
                            requested_level_indices(level_index+block_eigenvalue_offset), root_orientation_stage, &
                                & normalize=.true., &
                            abort_handler=abort_input_mpi)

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

            ! Publish exactly the arrays that enter the density contractions, including
            ! trivial and direct blocks and the first (undamped) SCF solution.
            call broadcast_values(shifted_eigenvalues(block_eigenvalue_offset+1), &
                int(eigenvector_counts_by_block(symmetry_block_index),int64))
            call broadcast_values(csf_mixing_coefficients(block_mixing_offset+1), &
                int(csf_count,int64)*eigenvector_counts_by_block(symmetry_block_index))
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
                        csf_mixing_coefficients(block_mixing_offset+1:block_mixing_offset+block_mixing_vectors), abort_input_mpi)
                end block
            end if

            deallocate(hamiltonian_values, stored_segment_end_offsets, matrix_partner_indices)

        end do
        if (mpi_rank == 0 .and. .not.first_hamiltonian_solve) deallocate(mixing_vector_workspace)
        first_hamiltonian_solve = .false.
    end subroutine solve_hamiltonian_blocks_mpi
end module solve_hamiltonian_blocks_mpi_interface
