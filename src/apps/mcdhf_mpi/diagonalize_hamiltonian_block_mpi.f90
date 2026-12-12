! Solve for selected eigenpairs using the distributed Hamiltonian matrix.
module diagonalize_hamiltonian_block_mpi_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: diagonalize_hamiltonian_block_mpi
contains

    ! Solve small blocks in the packed leading submatrix. Larger blocks use sparse Davidson iterations.
    subroutine diagonalize_hamiltonian_block_mpi(first_davidson_solve, print_details, symmetry_block_index, &
        block_csf_offset, block_eigenvalue_offset, block_mixing_offset, total_csf_count)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64, error_unit, output_unit
        use mpi_io_errors, only: abort_input_mpi
        use ci_root_phase, only: orient_ci_root
        use atomic_calculation_state, only: requested_level_indices
        use eigenstate_expansions, only: shifted_eigenvalues, csf_mixing_coefficients
        use hamiltonian_symmetry_blocks, only: csf_counts_by_block, eigenvector_counts_by_block, highest_selected_level_by_block
        use sparse_hamiltonian_storage, only: hamiltonian_values, stored_segment_end_offsets, matrix_partner_indices
        use mpi_state, only: mpi_allreduce, mpi_comm_world, mpi_double_precision, mpi_error_code, mpi_process_count, &
            mpi_rank, mpi_sum
        use orbital_csf_basis, only: csf_count
        use active_symmetry_block, only: active_block_index
        use mpi_sparse_matrix_product, only: multiply_mpi_sparse_matrix
        use mpi_initial_eigenvectors, only: estimate_mpi_initial_eigenvectors
        use davidson_eigensolver, only: davidson_matrix_vector_operator, solve_davidson_eigenpairs

        ! Procedure interfaces
        use blas_lapack_interfaces, only: dcopy
        implicit none (type, external)

        ! Arguments
        logical, intent(in) ::  first_davidson_solve
        integer, intent(in) :: symmetry_block_index
        integer, intent(in) :: block_csf_offset
        integer, intent(in) :: block_eigenvalue_offset
        integer, intent(in) :: block_mixing_offset
        integer             :: total_csf_count
        logical             :: print_details

        ! Local declarations
        integer :: storage_status
        integer :: requested_davidson_root_count, subspace_limit, real_workspace_size, effective_davidson_root_count, &
            & initial_vector_count, iteration_limit, &
            & submatrix_order_limit, expansion_block_size, &
            lowest_pair_index, highest_pair_index, integer_workspace_size, owned_csf_column_index, iteration_count, &
                & matrix_vector_product_count, davidson_vector_region_size, &
            & level_index, solved_root_index, &
            selected_mixing_vector_offset, csf_index
        integer, pointer :: integer_workspace(:), selected_pair_indices(:)
        real(real64) :: eigenvalue_tolerance, coefficient_tolerance, residual_tolerance
        real(real64), pointer :: real_workspace(:), matrix_diagonal(:), rank_local_matrix_diagonal(:)
        logical :: solve_high_end

        ! Select the symmetry block for the sparse matrix-vector callback.
        active_block_index = symmetry_block_index
        ! Trivial case
        if (csf_count == 1) then
            shifted_eigenvalues(block_eigenvalue_offset+1) = 0.0_real64
            csf_mixing_coefficients(block_mixing_offset+1) = 1.0_real64
        else
            ! Size the workspace from the largest requested eigenpair index.
            requested_davidson_root_count = highest_selected_level_by_block(symmetry_block_index)
            subspace_limit   = min (csf_count, 2*requested_davidson_root_count + 80)
            real_workspace_size = 2*csf_count*subspace_limit + subspace_limit*subspace_limit*2 + 11*subspace_limit + &
                & requested_davidson_root_count
            allocate(real_workspace(real_workspace_size), stat=storage_status)
            if (storage_status /= 0) error stop "diagonalize_hamiltonian_block_mpi: cannot allocate real_workspace"

            effective_davidson_root_count = min(requested_davidson_root_count,csf_counts_by_block(symmetry_block_index))
            initial_vector_count = effective_davidson_root_count
            iteration_limit = min(requested_davidson_root_count*200,csf_count)
            submatrix_order_limit = 4000
            !    Initial estimates for eigenvectors
            if (first_davidson_solve .or. (csf_count <= submatrix_order_limit) ) then
                call estimate_mpi_initial_eigenvectors (submatrix_order_limit, csf_count, initial_vector_count, real_workspace, &
                    & hamiltonian_values, &
                    & stored_segment_end_offsets(0:csf_count), &
                    & matrix_partner_indices)
            else
                ! Reuse the eigenpairs from the previous SCF iteration.
                davidson_vector_region_size = csf_count * effective_davidson_root_count
                do level_index = 1, eigenvector_counts_by_block(symmetry_block_index)
                    real_workspace( davidson_vector_region_size + requested_level_indices(level_index+block_eigenvalue_offset) ) = &
                        & shifted_eigenvalues(block_eigenvalue_offset+ &
                        level_index)
                    call dcopy (csf_count, csf_mixing_coefficients( block_mixing_offset + csf_count*(level_index-1) + &
                        1:block_mixing_offset + &
                        & csf_count*( &
                        & level_index-1)+ &
                        & (csf_count)),    1,    &
                        real_workspace( csf_count*(requested_level_indices(level_index+block_eigenvalue_offset)-1) + 1 :( &
                            csf_count*(requested_level_indices(level_index+ &
                        & block_eigenvalue_offset)-1) + 1 )+((csf_count)-1)), 1)
                end do
            end if

            ! The packed-submatrix solve supplies the final eigenpairs when it spans the full block.

            if (csf_count > submatrix_order_limit) then
                if (mpi_rank == 0) write (output_unit, "(a,/,a,t32,a,i0,/,a,t32,a,i0)") &
                    "Davidson eigensolver", "iteration_limit", "= ", iteration_limit, &
                    "requested_davidson_root_count", "= ", requested_davidson_root_count

                ! Call Davidson eigensolver

                expansion_block_size = 1
                lowest_pair_index = 1
                highest_pair_index = effective_davidson_root_count
                integer_workspace_size = 6*subspace_limit + requested_davidson_root_count
                eigenvalue_tolerance = 1.0e-17_real64

                coefficient_tolerance = 1.0e-9_real64
                residual_tolerance = 1.0e-9_real64
                ! Store the diagonals in a separate array and make it global
                allocate(matrix_diagonal(csf_count), stat=storage_status)
                if (storage_status /= 0) error stop "diagonalize_hamiltonian_block_mpi: cannot allocate matrix_diagonal"
                allocate(rank_local_matrix_diagonal(csf_count), stat=storage_status)
                if (storage_status /= 0) error stop "diagonalize_hamiltonian_block_mpi: cannot allocate rank_local_matrix_diagonal"
                do csf_index = 1, csf_count
                    rank_local_matrix_diagonal(csf_index) = 0.0_real64
                    matrix_diagonal(csf_index) = 0.0_real64
                end do

                do owned_csf_column_index = mpi_rank + 1, csf_count, mpi_process_count
                    rank_local_matrix_diagonal(owned_csf_column_index) = &
                        & hamiltonian_values(stored_segment_end_offsets(owned_csf_column_index))
                end do
                call mpi_allreduce (rank_local_matrix_diagonal, matrix_diagonal, csf_count, mpi_double_precision,  &
                    mpi_sum, mpi_comm_world, mpi_error_code)
                if (associated(rank_local_matrix_diagonal)) then
                    deallocate(rank_local_matrix_diagonal)
                else
                    write(error_unit,'(a)') "diagonalize_hamiltonian_block_mpi: rank_local_matrix_diagonal is not allocated"
                end if

                allocate(integer_workspace(integer_workspace_size), stat=storage_status)
                if (storage_status /= 0) error stop "diagonalize_hamiltonian_block_mpi: cannot allocate integer_workspace"
                allocate(selected_pair_indices(subspace_limit), stat=storage_status)
                if (storage_status /= 0) error stop "diagonalize_hamiltonian_block_mpi: cannot allocate selected_pair_indices"
                if (csf_count>1000) then
                    call solve_davidson_eigenpairs (multiply_mpi_sparse_matrix,csf_count,subspace_limit,matrix_diagonal, &
                        & lowest_pair_index,highest_pair_index, &
                        & selected_pair_indices,initial_vector_count,expansion_block_size, &
                        eigenvalue_tolerance, coefficient_tolerance, residual_tolerance, iteration_limit, &
                        & real_workspace, real_workspace_size, integer_workspace, integer_workspace_size, &
                        solve_high_end, iteration_count, matrix_vector_product_count, mpi_error_code)
                end if
                if (associated(matrix_diagonal)) then
                    deallocate(matrix_diagonal)
                else
                    write(error_unit,'(a)') "diagonalize_hamiltonian_block_mpi: matrix_diagonal is not allocated"
                end if
                if (associated(integer_workspace)) then
                    deallocate(integer_workspace)
                else
                    write(error_unit,'(a)') "diagonalize_hamiltonian_block_mpi: integer_workspace is not allocated"
                end if
                if (associated(selected_pair_indices)) then
                    deallocate(selected_pair_indices)
                else
                    write(error_unit,'(a)') "diagonalize_hamiltonian_block_mpi: selected_pair_indices is not allocated"
                end if

                if (mpi_rank == 0) then
                    write (output_unit, "(a,t32,a,i0)") "iteration_count", "= ", iteration_count, &
                        "matrix_vector_product_count", "= ", matrix_vector_product_count
                    if (mpi_error_code /= 0) then
                        write (error_unit,'(" Davidson eigensolver returned mpi_error_code = ",1i4)') mpi_error_code
                    end if
                end if
            end if
            ! Copy the requested eigenpairs from the workspace.
            davidson_vector_region_size = csf_count*effective_davidson_root_count
            do level_index = 1, eigenvector_counts_by_block(symmetry_block_index)
                shifted_eigenvalues(block_eigenvalue_offset+level_index) = real_workspace(davidson_vector_region_size + &
                    & requested_level_indices(level_index + block_eigenvalue_offset))
                call dcopy (csf_count, real_workspace(csf_count*(requested_level_indices(level_index + &
                    block_eigenvalue_offset) - 1) + &
                    1:csf_count*(requested_level_indices( &
                    & level_index &
                    & + block_eigenvalue_offset) - 1)+ &
                    & (csf_count)), 1, &
                    & csf_mixing_coefficients( block_mixing_offset+csf_count*(level_index-1)+1:block_mixing_offset+csf_count* &
                        (level_index-1)+( &
                    & csf_count)), 1)
            end do
            !
            ! Deallocate storage
            if (associated(real_workspace)) then
                deallocate(real_workspace)
            else
                write(error_unit,'(a)') "diagonalize_hamiltonian_block_mpi: real_workspace is not allocated"
            end if
        end if
        do solved_root_index = 1, eigenvector_counts_by_block(symmetry_block_index)
            ! Find the dominant component of each eigenvector
            selected_mixing_vector_offset = block_mixing_offset + csf_count*(solved_root_index - 1)

            call orient_ci_root(csf_mixing_coefficients(selected_mixing_vector_offset+1:selected_mixing_vector_offset+ &
                & csf_count), symmetry_block_index, &
                requested_level_indices(solved_root_index+block_eigenvalue_offset), "diagonalization", normalize=.false., &
                abort_handler=abort_input_mpi)
        end do

        return
    end subroutine diagonalize_hamiltonian_block_mpi
end module diagonalize_hamiltonian_block_mpi_interface
