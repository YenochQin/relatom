! Form starting eigenvector estimates from the stored sparse Hamiltonian.
module initialize_sparse_eigenvectors_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: initialize_sparse_eigenvectors
contains

    subroutine initialize_sparse_eigenvectors (initial_submatrix_limit, csf_count, mpi_rank, mpi_process_count, &
        initial_vector_count, trial_basis, restart_matrix_unit, hamiltonian_energy_shift)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64, error_unit

        ! Procedure interfaces
        use blas_lapack_interfaces, only: dcopy, dspevx

        ! Module dependencies
        use mpi_utilities, only: allreduce_mpi_real_sum

        ! Procedure interfaces
        use blas_lapack_interfaces, only: slamch
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: initial_submatrix_limit, csf_count, mpi_rank, mpi_process_count, initial_vector_count, &
            & restart_matrix_unit
        real(real64), intent(in) :: hamiltonian_energy_shift
        real(real64), intent(inout):: trial_basis(*)

        ! Local declarations
        integer :: storage_status
        real(real64), pointer :: packed_submatrix(:), trial_eigenvalues(:), submatrix_eigenvectors(:), real_workspace(:), &
            & stored_row_values(:)
        integer, pointer :: integer_workspace(:), failed_eigenvector_indices(:), stored_partner_indices(:)
        integer :: in, initial_submatrix_order, file_csf_count, file_first_order_cutoff, file_mpi_rank, &
            & file_mpi_process_count, lapack_status, &
            initialization_status, matrix_row_index, packed_row_offset, stored_entry_count, stored_entry_index, &
                & computed_eigenvector_count
        integer :: trial_vector_index
        real(real64) :: stored_closed_shell_breit_shift, absolute_eigenvalue_tolerance
        ! Limit the leading submatrix used to initialize the trial vectors.
        initial_submatrix_order = min (initial_submatrix_limit, csf_count)

        allocate(packed_submatrix((initial_submatrix_order*(initial_submatrix_order+1))/2), stat=storage_status)
        if (storage_status /= 0) error stop "initialize_sparse_eigenvectors: cannot allocate packed_submatrix"
        packed_submatrix = 0.0_real64

        allocate(stored_row_values(csf_count), stat=storage_status)
        if (storage_status /= 0) error stop "initialize_sparse_eigenvectors: cannot allocate stored_row_values"
        allocate(stored_partner_indices(csf_count), stat=storage_status)
        if (storage_status /= 0) error stop "initialize_sparse_eigenvectors: cannot allocate stored_partner_indices"
        read (restart_matrix_unit) file_csf_count, file_first_order_cutoff, file_mpi_rank, file_mpi_process_count
        if (csf_count /= file_csf_count .or.  mpi_rank /= file_mpi_rank                      &
            .or. file_mpi_process_count /= mpi_process_count)                        &
            stop "initialize_sparse_eigenvectors: restart file CSF count mismatch"

        ! Store the lower-triangular rows as upper-triangular columns for LAPACK.

        do matrix_row_index = mpi_rank + 1, initial_submatrix_order, mpi_process_count
            packed_row_offset = (matrix_row_index*(matrix_row_index-1))/2
            read (restart_matrix_unit) stored_entry_count,stored_closed_shell_breit_shift, &
                & (stored_row_values(stored_entry_index),stored_entry_index=1,stored_entry_count), &
                (stored_partner_indices(stored_entry_index),stored_entry_index=1,stored_entry_count)
            stored_row_values(stored_entry_count) = stored_row_values(stored_entry_count) - hamiltonian_energy_shift
            ! Shift the diagonal
            do stored_entry_index = 1, stored_entry_count
                packed_submatrix(stored_partner_indices(stored_entry_index) + packed_row_offset) = &
                    & stored_row_values(stored_entry_index)
            end do
        end do

        ! Combine the leading submatrix across ranks.

        call allreduce_mpi_real_sum (packed_submatrix, (initial_submatrix_order*(initial_submatrix_order+1))/2)

        if (associated(stored_row_values)) then
            deallocate(stored_row_values)
        else
            write(error_unit,'(a)') "initialize_sparse_eigenvectors: stored_row_values is not allocated"
        end if
        if (associated(stored_partner_indices)) then
            deallocate(stored_partner_indices)
        else
            write(error_unit,'(a)') "initialize_sparse_eigenvectors: stored_partner_indices is not allocated"
        end if

        allocate(trial_eigenvalues(initial_submatrix_order), stat=storage_status)
        if (storage_status /= 0) error stop "initialize_sparse_eigenvectors: cannot allocate trial_eigenvalues"
        allocate(submatrix_eigenvectors(initial_submatrix_order*initial_vector_count), stat=storage_status)
        if (storage_status /= 0) error stop "initialize_sparse_eigenvectors: cannot allocate submatrix_eigenvectors"
        allocate(real_workspace(8*initial_submatrix_order), stat=storage_status)
        if (storage_status /= 0) error stop "initialize_sparse_eigenvectors: cannot allocate real_workspace"
        allocate(integer_workspace(5*initial_submatrix_order), stat=storage_status)
        if (storage_status /= 0) error stop "initialize_sparse_eigenvectors: cannot allocate integer_workspace"
        allocate(failed_eigenvector_indices(initial_submatrix_order), stat=storage_status)
        if (storage_status /= 0) error stop "initialize_sparse_eigenvectors: cannot allocate failed_eigenvector_indices"

        absolute_eigenvalue_tolerance = 2*slamch("S")
        ! Diagonalize the leading submatrix for the initial trial vectors.
        call dspevx ("V","I","U",                                     &
            initial_submatrix_order,packed_submatrix,-1.0_real64,-1.0_real64,1,initial_vector_count,absolute_eigenvalue_tolerance, &
            computed_eigenvector_count,trial_eigenvalues,submatrix_eigenvectors,initial_submatrix_order,real_workspace, &
                & integer_workspace,failed_eigenvector_indices,lapack_status)
        initialization_status = -abs (lapack_status)

        trial_basis(:csf_count*initial_vector_count) = 0.0_real64
        ! Embed the trial vectors in the full CSF basis.
        do trial_vector_index = 1, initial_vector_count
            call dcopy (initial_submatrix_order, &
                & submatrix_eigenvectors(initial_submatrix_order*(trial_vector_index-1)+1:initial_submatrix_order*( &
                & trial_vector_index-1)+(initial_submatrix_order)),1, trial_basis(csf_count*(trial_vector_index-1)+1), 1)
        end do
        call dcopy (initial_vector_count, trial_eigenvalues,1,trial_basis(initial_vector_count*csf_count+1),1)

        if (associated(packed_submatrix)) then
            deallocate(packed_submatrix)
        else
            write(error_unit,'(a)') "initialize_sparse_eigenvectors: packed_submatrix is not allocated"
        end if
        if (associated(trial_eigenvalues)) then
            deallocate(trial_eigenvalues)
        else
            write(error_unit,'(a)') "initialize_sparse_eigenvectors: trial_eigenvalues is not allocated"
        end if
        if (associated(submatrix_eigenvectors)) then
            deallocate(submatrix_eigenvectors)
        else
            write(error_unit,'(a)') "initialize_sparse_eigenvectors: submatrix_eigenvectors is not allocated"
        end if
        if (associated(real_workspace)) then
            deallocate(real_workspace)
        else
            write(error_unit,'(a)') "initialize_sparse_eigenvectors: real_workspace is not allocated"
        end if
        if (associated(integer_workspace)) then
            deallocate(integer_workspace)
        else
            write(error_unit,'(a)') "initialize_sparse_eigenvectors: integer_workspace is not allocated"
        end if
        if (associated(failed_eigenvector_indices)) then
            deallocate(failed_eigenvector_indices)
        else
            write(error_unit,'(a)') "initialize_sparse_eigenvectors: failed_eigenvector_indices is not allocated"
        end if

        return
    end subroutine initialize_sparse_eigenvectors
end module initialize_sparse_eigenvectors_interface
