! Solve the shifted Hamiltonian before applying any mixing damping.
module diagonalize_hamiltonian_block_mpi_interface
    use, intrinsic :: iso_fortran_env, only: int64, real64, output_unit
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use mpi_io_errors, only: abort_input_mpi, fail_input_io_mpi
    use mpi_davidson, only: mpi_davidson_session, allocate_davidson_workspace, check_block_parameters
    use mpi_davidson_checks, only: check_mpi
    use mpi_state, only: mpi_process_count, mpi_rank, mpi_bcast, mpi_logical, mpi_comm_world
    use mpi_utilities, only: allreduce_mpi_real_sum
    use mpi_sparse_matrix_product, only: multiply_mpi_sparse_matrix
    use mpi_initial_eigenvectors, only: estimate_mpi_initial_eigenvectors
    use ci_root_phase, only: orient_ci_root
    use atomic_calculation_state, only: requested_level_indices
    use eigenstate_expansions, only: shifted_eigenvalues, csf_mixing_coefficients
    use hamiltonian_symmetry_blocks, only: csf_counts_by_block, eigenvector_counts_by_block, highest_selected_level_by_block
    use sparse_hamiltonian_storage, only: hamiltonian_values, stored_segment_end_offsets, matrix_partner_indices
    use orbital_csf_basis, only: csf_count
    use active_symmetry_block, only: active_block_index
    implicit none (type, external)
    private
    public :: diagonalize_hamiltonian_block_mpi
contains
    subroutine diagonalize_hamiltonian_block_mpi(first_davidson_solve, print_details, symmetry_block_index, &
        block_csf_offset, block_eigenvalue_offset, block_mixing_offset, total_csf_count)
        logical, intent(in) :: first_davidson_solve, print_details
        integer, intent(in) :: symmetry_block_index, block_csf_offset, block_eigenvalue_offset, block_mixing_offset, total_csf_count
        integer, parameter :: leading_order = 4000
        integer :: n, roots, levels, limit, budget, column, level, root, destination, source, status, iterations, products
        real(real64), allocatable :: workspace(:), diagonal(:)
        type(mpi_davidson_session) :: session
        logical :: warm

        active_block_index = symmetry_block_index
        n = csf_count
        roots = highest_selected_level_by_block(symmetry_block_index)
        levels = eigenvector_counts_by_block(symmetry_block_index)
        call check_block_parameters([symmetry_block_index,n,roots,levels,block_csf_offset,block_eigenvalue_offset, &
            block_mixing_offset])
        if (n /= csf_counts_by_block(symmetry_block_index) .or. block_csf_offset < 0 .or. &
            block_csf_offset > total_csf_count-n .or. block_eigenvalue_offset < 0 .or. block_mixing_offset < 0 .or. &
            levels < 1 .or. levels > roots .or. roots > min(leading_order,n) .or. &
            block_eigenvalue_offset+int(levels,int64) > min(size(shifted_eigenvalues),size(requested_level_indices)) .or. &
            block_mixing_offset+int(n,int64)*levels > size(csf_mixing_coefficients,kind=int64)) &
            call fail_input_io_mpi(0,-1,"Invalid MCDHF block or root offsets")
        associate(indices => requested_level_indices(block_eigenvalue_offset+1:block_eigenvalue_offset+levels))
            call check_block_parameters(indices)
            if (minval(indices) < 1 .or. maxval(indices) /= roots) call fail_input_io_mpi(0,-1,"Invalid MCDHF root")
            if (n == 1) then
                shifted_eigenvalues(block_eigenvalue_offset+1) = 0
                csf_mixing_coefficients(block_mixing_offset+1) = 1
                return
            end if
            limit = 0
            if (n > leading_order) limit = min(n,2*roots+80)
            call allocate_davidson_workspace(n,roots,limit,workspace)
            warm = .false.
            if (mpi_rank == 0 .and. limit > 0 .and. .not. first_davidson_solve) &
                warm = reuse_complete_basis(indices,roots,n,block_mixing_offset,workspace)
            call mpi_bcast(warm,1,mpi_logical,0,mpi_comm_world,status)
            call check_mpi(status,"MCDHF initial basis selection")
            if (.not. warm) call estimate_mpi_initial_eigenvectors(leading_order,n,roots,workspace,hamiltonian_values, &
                stored_segment_end_offsets,matrix_partner_indices,symmetry_block_index)

            if (limit > 0) then
                budget = min(roots*200,n)
                if (mpi_rank == 0) write(output_unit,'(a,/,a,t32,a,i0,/,a,t32,a,i0,/,a,l1)') &
                    "Davidson eigensolver", "iteration_limit", "= ", budget, &
                    "requested_davidson_root_count", "= ", roots, "Davidson warm start=", warm
                allocate(diagonal(n),stat=status)
                if (status /= 0) call fail_input_io_mpi(status,-1,"MCDHF diagonal allocation")
                diagonal = 0
                do column = mpi_rank+1,n,mpi_process_count
                    diagonal(column) = hamiltonian_values(stored_segment_end_offsets(column))
                end do
                call allreduce_mpi_real_sum(diagonal,n)
                call session%solve(multiply_mpi_sparse_matrix,symmetry_block_index,2,diagonal,roots,limit,1,budget, &
                    workspace,iterations,products,status,report=print_details)
                if (status /= 0) then
                    call abort_input_mpi()
                    return
                end if
                if (mpi_rank == 0) write(output_unit,'(a,t32,a,i0)') "iteration_count", "= ", iterations, &
                    "matrix_vector_product_count", "= ", products
            end if

            ! Only the owner phases and damps. The block driver publishes the final vectors.
            if (mpi_rank /= 0) return
            do level = 1,levels
                root = indices(level)
                source = (root-1)*n
                destination = block_mixing_offset+(level-1)*n
                shifted_eigenvalues(block_eigenvalue_offset+level) = workspace(n*roots+root)
                csf_mixing_coefficients(destination+1:destination+n) = workspace(source+1:source+n)
                call orient_ci_root(csf_mixing_coefficients(destination+1:destination+n),symmetry_block_index, &
                    root,"diagonalization",normalize=.false.,abort_handler=abort_input_mpi)
            end do
        end associate
    end subroutine

    ! A gapped selection has no previous vector for at least one interior root.
    ! Fall back to the full cold estimate instead of mixing two unrelated bases.
    logical function reuse_complete_basis(indices, roots, n, offset, workspace) result(valid)
        integer, intent(in) :: indices(:), roots, n, offset
        real(real64), intent(inout) :: workspace(:)
        integer :: level, source, destination, other
        real(real64) :: tolerance
        valid = .false.
        if (size(indices) /= roots) return
        tolerance = n*epsilon(1.0_real64)
        do level = 1,roots
            if (any(indices(:level-1) == indices(level))) return
            source = offset+(level-1)*n
            destination = (indices(level)-1)*n
            associate(vector => csf_mixing_coefficients(source+1:source+n))
                if (.not. all(ieee_is_finite(vector))) return
                if (abs(norm2(vector)-1) > tolerance) return
                do other = offset,source-n,n
                    if (abs(dot_product(vector,csf_mixing_coefficients(other+1:other+n))) > tolerance) return
                end do
                workspace(destination+1:destination+n) = vector
            end associate
        end do
        valid = .true.
    end function
end module diagonalize_hamiltonian_block_mpi_interface
