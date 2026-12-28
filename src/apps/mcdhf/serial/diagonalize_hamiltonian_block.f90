! Solve for the requested eigenpairs of a Hamiltonian symmetry block.
module diagonalize_hamiltonian_block_interface
    use scf_policy, only: detailed_scf
    implicit none (type, external)

    ! Module interface
    private
    public :: diagonalize_hamiltonian_block
contains

    ! Solve small blocks in the packed leading submatrix. Larger blocks use sparse Davidson iterations.
    subroutine diagonalize_hamiltonian_block(first_davidson_solve, print_details, symmetry_block_index, &
        block_csf_offset, block_eigenvalue_offset, block_mixing_offset, total_csf_count, options, validated_warm)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: int64, real64, error_unit, output_unit
        use memory_ledger, only: memory_object
        use solver_dimensions, only: davidson_options, davidson_workspace_size
        use mcdhf_solver_memory, only: basis_boundary
        use mcdhf_initial_basis, only: reuse_complete_basis
        use ci_root_phase, only: orient_ci_root
        use atomic_calculation_state, only: requested_level_indices
        use eigenstate_expansions, only: shifted_eigenvalues, csf_mixing_coefficients
        use hamiltonian_symmetry_blocks, only: csf_counts_by_block, eigenvector_counts_by_block, highest_selected_level_by_block
        use sparse_hamiltonian_storage, only: hamiltonian_values, stored_segment_end_offsets, matrix_partner_indices
        use serial_mpi_context, only: mpi_process_count, mpi_rank
        use orbital_csf_basis, only: csf_count
        use sparse_symmetric_matvec, only: multiply_sparse_symmetric_matrix
        use sparse_eigensolver_initial_basis, only: estimate_sparse_initial_basis
        use davidson_eigensolver, only: davidson_matrix_vector_operator, solve_davidson_eigenpairs

        ! Procedure interfaces
        use blas_lapack_interfaces, only: dcopy
        implicit none (type, external)

        ! Arguments
        logical, optional, intent(in) :: validated_warm
        type(davidson_options), intent(in) :: options
        logical, intent(in) ::  first_davidson_solve
        integer, intent(in) :: symmetry_block_index
        integer, intent(in) :: block_csf_offset
        integer, intent(in) :: block_eigenvalue_offset
        integer, intent(in) :: block_mixing_offset
        integer  :: total_csf_count
        logical  :: print_details

        ! Local declarations
        integer :: submatrix_order_limit
        integer :: storage_status, levels
        integer :: requested_davidson_root_count, subspace_limit, real_workspace_size, effective_davidson_root_count, &
            & initial_vector_count, iteration_limit, &
            & expansion_block_size, &
            lowest_pair_index, highest_pair_index, integer_workspace_size, csf_index, iteration_count, &
            & matrix_vector_product_count, davidson_vector_region_size, level_index, solved_root_index, &
            selected_mixing_vector_offset, eigensolver_status
        integer, pointer :: integer_workspace(:), selected_pair_indices(:)
        real(real64) :: eigenvalue_tolerance, coefficient_tolerance, residual_tolerance
        real(real64), pointer :: real_workspace(:), matrix_diagonal(:)
        type(memory_object) :: basis,diagonal,integers,selected
        logical :: solve_high_end, warm

        ! Select the symmetry block for the sparse matrix-vector callback.
        ! Trivial case
        if (csf_count == 1) then
            shifted_eigenvalues(block_eigenvalue_offset+1) = 0.0_real64
            csf_mixing_coefficients(block_mixing_offset+1) = 1.0_real64
        else
            ! Size the workspace from the largest requested eigenpair index.
            submatrix_order_limit = options%initial_order(csf_count)
            requested_davidson_root_count = highest_selected_level_by_block(symmetry_block_index)
            if (requested_davidson_root_count < 1 .or. requested_davidson_root_count > min(csf_count,submatrix_order_limit)) &
                error stop "Invalid MCDHF initial root interval"
            subspace_limit = options%subspace_limit(csf_count,requested_davidson_root_count)
            real_workspace_size = davidson_workspace_size(csf_count,requested_davidson_root_count,subspace_limit)
            if (real_workspace_size == 0) error stop "MCDHF Davidson workspace offsets overflow"
            call basis%request('solver_basis',mpi_rank,symmetry_block_index,8_int64*real_workspace_size)
            allocate(real_workspace(real_workspace_size), stat=storage_status)
            call basis%acquire(storage_status)
            if (storage_status /= 0) error stop "diagonalize_hamiltonian_block: cannot allocate real_workspace"

            effective_davidson_root_count = min(requested_davidson_root_count,csf_counts_by_block(symmetry_block_index))
            initial_vector_count = effective_davidson_root_count
            iteration_limit = options%mcdhf_iteration_limit(csf_count,requested_davidson_root_count)
            ! Davidson needs every column through the largest requested root.
            warm = .false.
            if (.not. first_davidson_solve .and. subspace_limit > 0) then
                levels = eigenvector_counts_by_block(symmetry_block_index)
                warm = reuse_complete_basis(requested_level_indices(block_eigenvalue_offset+1:block_eigenvalue_offset+levels), &
                    initial_vector_count, csf_count, block_mixing_offset, real_workspace,validated_warm)
            end if
            if (.not. warm) then
                call estimate_sparse_initial_basis(submatrix_order_limit, csf_count, initial_vector_count, real_workspace, &
                    hamiltonian_values, stored_segment_end_offsets, matrix_partner_indices)
            end if

            call basis%touch(8_int64*csf_count*requested_davidson_root_count)
            call basis_boundary(symmetry_block_index,requested_davidson_root_count,subspace_limit,warm,real_workspace)
            ! The packed-submatrix solve supplies the final eigenpairs when it spans the full block.

            if (subspace_limit > 0) then
                if (detailed_scf) write (output_unit, "(a,/,a,t32,a,i0,/,a,t32,a,i0)") &
                    "Davidson eigensolver", "iteration_limit", "= ", iteration_limit, &
                    "requested_davidson_root_count", "= ", requested_davidson_root_count

                if (detailed_scf) write (output_unit, "(a,l1)") "Davidson warm start=", warm

                ! Call Davidson eigensolver

                expansion_block_size = options%expansion_width(effective_davidson_root_count,.false.)
                if (detailed_scf) call options%report_block(csf_count,effective_davidson_root_count,subspace_limit, &
                    expansion_block_size,iteration_limit)
                lowest_pair_index = 1
                highest_pair_index = effective_davidson_root_count
                integer_workspace_size = 6*subspace_limit + requested_davidson_root_count
                eigenvalue_tolerance = options%eigenvalue_tolerance

                coefficient_tolerance = options%coefficient_tolerance
                residual_tolerance = options%residual_tolerance
                ! Store the diagonals in a separate array and make it global
                call diagonal%request('solver_diagonal',mpi_rank,symmetry_block_index,8_int64*csf_count)
                allocate(matrix_diagonal(csf_count), stat=storage_status)
                call diagonal%acquire(storage_status,promised=8_int64*csf_count)
                if (storage_status /= 0) error stop "diagonalize_hamiltonian_block: cannot allocate matrix_diagonal"

                do csf_index = mpi_rank + 1, csf_count, mpi_process_count
                    matrix_diagonal(csf_index) = hamiltonian_values(stored_segment_end_offsets(csf_index))
                end do

                call diagonal%touch()
                call integers%request('solver_integers',mpi_rank,symmetry_block_index,4_int64*integer_workspace_size)
                allocate(integer_workspace(integer_workspace_size), stat=storage_status)
                call integers%acquire(storage_status)
                if (storage_status /= 0) error stop "diagonalize_hamiltonian_block: cannot allocate integer_workspace"
                call selected%request('solver_selection',mpi_rank,symmetry_block_index,4_int64*subspace_limit)
                allocate(selected_pair_indices(subspace_limit), stat=storage_status)
                call selected%acquire(storage_status)
                if (storage_status /= 0) error stop "diagonalize_hamiltonian_block: cannot allocate selected_pair_indices"
                call basis_boundary(symmetry_block_index,requested_davidson_root_count,subspace_limit,warm, &
                    real_workspace,matrix_diagonal,integer_workspace,selected_pair_indices)
                call solve_davidson_eigenpairs (multiply_sparse_symmetric_matrix, csf_count, subspace_limit, matrix_diagonal, &
                    & lowest_pair_index, highest_pair_index, &
                    & selected_pair_indices, initial_vector_count, expansion_block_size, &
                    eigenvalue_tolerance, coefficient_tolerance, residual_tolerance, iteration_limit, &
                    & real_workspace, real_workspace_size, integer_workspace, integer_workspace_size, &
                    solve_high_end, iteration_count, matrix_vector_product_count, eigensolver_status)

                if (associated(matrix_diagonal)) then
                    deallocate(matrix_diagonal)
                    call diagonal%release()
                else
                    write(error_unit,'(a)') "diagonalize_hamiltonian_block: matrix_diagonal is not allocated"
                end if
                if (associated(integer_workspace)) then
                    deallocate(integer_workspace)
                    call integers%release()
                else
                    write(error_unit,'(a)') "diagonalize_hamiltonian_block: integer_workspace is not allocated"
                end if
                if (associated(selected_pair_indices)) then
                    deallocate(selected_pair_indices)
                    call selected%release()
                else
                    write(error_unit,'(a)') "diagonalize_hamiltonian_block: selected_pair_indices is not allocated"
                end if

                if (detailed_scf) write (output_unit, "(a,t32,a,i0)") "iteration_count", "= ", iteration_count, &
                        "matrix_vector_product_count", "= ", matrix_vector_product_count
                if (eigensolver_status /= 0) then
                    write(error_unit, '(a,i0,a,i0)') "MCDHF Davidson failed, block=", symmetry_block_index, &
                        " status=", eigensolver_status
                    error stop 1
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
                call basis%release()
            else
                write(error_unit,'(a)') "diagonalize_hamiltonian_block: real_workspace is not allocated"
            end if
        end if
        do solved_root_index = 1, eigenvector_counts_by_block(symmetry_block_index)
            ! Find the dominant component of each eigenvector
            selected_mixing_vector_offset = block_mixing_offset + csf_count*(solved_root_index - 1)

            call orient_ci_root(csf_mixing_coefficients(selected_mixing_vector_offset+1:selected_mixing_vector_offset+ &
                & csf_count), symmetry_block_index, &
                requested_level_indices(solved_root_index+block_eigenvalue_offset), "diagonalization", normalize=.false.)
        end do

        return
    end subroutine diagonalize_hamiltonian_block
end module diagonalize_hamiltonian_block_interface
