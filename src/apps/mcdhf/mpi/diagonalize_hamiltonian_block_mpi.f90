! Solve the shifted Hamiltonian before applying any mixing damping.
module diagonalize_hamiltonian_block_mpi_interface
    use, intrinsic :: iso_fortran_env, only: int64, real64, output_unit
    use memory_ledger, only: memory_object
    use mcdhf_solver_memory, only: basis_boundary
    use mcdhf_initial_basis, only: reuse_complete_basis
    use mpi_io_errors, only: abort_input_mpi, fail_input_io_mpi
    use solver_dimensions, only: davidson_options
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
    use scf_policy, only: detailed_scf
    implicit none (type, external)
    private
    public :: diagonalize_hamiltonian_block_mpi
contains
    subroutine diagonalize_hamiltonian_block_mpi(first_davidson_solve, print_details, symmetry_block_index, &
        block_csf_offset, block_eigenvalue_offset, block_mixing_offset, total_csf_count, options, validated_warm)
        logical, optional, intent(in) :: validated_warm
        type(davidson_options), intent(in) :: options
        logical, intent(in) :: first_davidson_solve, print_details
        integer, intent(in) :: symmetry_block_index, block_csf_offset, block_eigenvalue_offset, block_mixing_offset, total_csf_count
        integer :: leading_order, width
        integer :: n, roots, levels, limit, budget, column, level, root, destination, source, status, iterations, products
        real(real64), allocatable :: workspace(:), diagonal(:)
        type(mpi_davidson_session) :: session
        type(memory_object) :: basis,diagonal_storage
        logical :: warm

        n = csf_count
        leading_order = options%initial_order(n)
        roots = highest_selected_level_by_block(symmetry_block_index)
        levels = eigenvector_counts_by_block(symmetry_block_index)
        call check_block_parameters([symmetry_block_index,n,roots,levels,block_csf_offset,block_eigenvalue_offset, &
            block_mixing_offset,options%direct_diagonalization_limit,leading_order,options%extra_subspace_columns])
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
            limit = options%subspace_limit(n,roots)
            call allocate_davidson_workspace(n,roots,limit,workspace,basis,symmetry_block_index)
            warm = .false.
            if (mpi_rank == 0 .and. limit > 0 .and. .not. first_davidson_solve) &
                warm = reuse_complete_basis(indices,roots,n,block_mixing_offset,workspace,validated_warm)
            if (present(validated_warm)) then
                warm = validated_warm
            else
                call mpi_bcast(warm,1,mpi_logical,0,mpi_comm_world,status)
                call check_mpi(status,"MCDHF initial basis selection")
            end if
            if (.not. warm) call estimate_mpi_initial_eigenvectors(leading_order,n,roots,workspace,hamiltonian_values, &
                stored_segment_end_offsets,matrix_partner_indices,symmetry_block_index)

            if (mpi_rank==0) call basis%touch(8_int64*n*roots)
            call basis_boundary(symmetry_block_index,roots,limit,warm,workspace)
            if (limit > 0) then
                budget = options%mcdhf_iteration_limit(n,roots)
                width = options%expansion_width(roots,.false.)
                if (mpi_rank == 0.and.detailed_scf) call options%report_block(n,roots,limit,width,budget)
                if (mpi_rank == 0.and.detailed_scf) write(output_unit,'(a,/,a,t32,a,i0,/,a,t32,a,i0,/,a,l1)') &
                    "Davidson eigensolver", "iteration_limit", "= ", budget, &
                    "requested_davidson_root_count", "= ", roots, "Davidson warm start=", warm
                call diagonal_storage%request('solver_diagonal',mpi_rank,symmetry_block_index,8_int64*n)
                allocate(diagonal(n),stat=status)
                call diagonal_storage%acquire(status,promised=8_int64*n)
                if (status /= 0) call fail_input_io_mpi(status,-1,"MCDHF diagonal allocation")
                diagonal = 0
                call diagonal_storage%touch()
                do column = mpi_rank+1,n,mpi_process_count
                    diagonal(column) = hamiltonian_values(stored_segment_end_offsets(column))
                end do
                call allreduce_mpi_real_sum(diagonal,n)
                call basis_boundary(symmetry_block_index,roots,limit,warm,workspace,diagonal)
                call session%solve(multiply_mpi_sparse_matrix,symmetry_block_index,2,diagonal,roots,limit,width,budget, &
                    workspace,iterations,products,status,report=print_details,options=options)
                if (status /= 0) then
                    call abort_input_mpi()
                    return
                end if
                if (mpi_rank == 0.and.detailed_scf) write(output_unit,'(a,t32,a,i0)') "iteration_count", "= ", iterations, &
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
end module diagonalize_hamiltonian_block_mpi_interface
