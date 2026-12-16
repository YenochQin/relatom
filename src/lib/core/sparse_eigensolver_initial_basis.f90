! Diagonalize the leading Hamiltonian submatrix to supply starting vectors and eigenvalues.
module sparse_eigensolver_initial_basis
    implicit none (type, external)

    ! Module interface
    private
    public :: estimate_sparse_initial_basis
contains
    subroutine estimate_sparse_initial_basis(maximum_submatrix_order, csf_count, requested_eigenvector_count, &
        & start_vectors_and_eigenvalues, &
        & sparse_matrix_values, column_end_offsets, row_indices)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64, int64, error_unit
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
        use blas_lapack_interfaces, only: dcopy, dspevx
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: maximum_submatrix_order
        integer, intent(in) :: csf_count
        integer, intent(in) :: requested_eigenvector_count
        integer(int64), intent(in) :: column_end_offsets(0:)
        integer, intent(in) :: row_indices(*)
        real(real64) :: start_vectors_and_eigenvalues(*)
        real(real64), intent(in) :: sparse_matrix_values(*)

        ! Local declarations
        integer :: storage_status
        integer(int64) :: previous_sparse_column_end, sparse_entry_index
        integer :: submatrix_order, column_index, packed_column_offset, &
            & found_eigenvector_count, lapack_status

        integer, pointer :: integer_workspace(:),failed_eigenvector_indices(:)
        real(real64), pointer :: packed_submatrix(:), eigenvalues(:),eigenvectors(:), real_workspace(:)

        ! Convert the leading sparse block to LAPACK upper-triangle packed storage.
        submatrix_order = min(maximum_submatrix_order,csf_count)
        if (requested_eigenvector_count < 1 .or. requested_eigenvector_count > submatrix_order) &
            error stop "Invalid initial Hamiltonian root count"
        allocate(packed_submatrix((submatrix_order*(submatrix_order + 1))/2), stat=storage_status)
        if (storage_status /= 0) error stop "estimate_sparse_initial_basis: cannot allocate packed_submatrix"
        packed_submatrix = 0.0_real64

        previous_sparse_column_end = 0
        do column_index = 1, submatrix_order
            packed_column_offset = (column_index*(column_index - 1))/2
            do sparse_entry_index = previous_sparse_column_end + 1, column_end_offsets(column_index)
                packed_submatrix(row_indices(sparse_entry_index)+packed_column_offset) = sparse_matrix_values(sparse_entry_index)
            end do
            previous_sparse_column_end = column_end_offsets(column_index)
        end do

        allocate(eigenvalues(submatrix_order), stat=storage_status)
        if (storage_status /= 0) error stop "estimate_sparse_initial_basis: cannot allocate eigenvalues"
        allocate(eigenvectors(submatrix_order*requested_eigenvector_count), stat=storage_status)
        if (storage_status /= 0) error stop "estimate_sparse_initial_basis: cannot allocate eigenvectors"
        allocate(real_workspace(8*submatrix_order), stat=storage_status)
        if (storage_status /= 0) error stop "estimate_sparse_initial_basis: cannot allocate real_workspace"
        allocate(integer_workspace(8*submatrix_order), stat=storage_status)
        if (storage_status /= 0) error stop "estimate_sparse_initial_basis: cannot allocate integer_workspace"
        allocate(failed_eigenvector_indices(submatrix_order), stat=storage_status)
        if (storage_status /= 0) error stop "estimate_sparse_initial_basis: cannot allocate failed_eigenvector_indices"

        if (.not. all(ieee_is_finite(packed_submatrix))) error stop "Nonfinite initial Hamiltonian"
        call dspevx ("V", "I", "U", submatrix_order, packed_submatrix, &
            -1.0_real64, -1.0_real64, 1, requested_eigenvector_count, 0.0_real64, found_eigenvector_count, eigenvalues, &
            & eigenvectors, submatrix_order, real_workspace, integer_workspace, failed_eigenvector_indices, &
            lapack_status)
        if (lapack_status /= 0) then
            write(error_unit, '(a,i0)') "Initial Hamiltonian DSPEVX failed, status=", lapack_status
            error stop 1
        end if
        if (found_eigenvector_count /= requested_eigenvector_count) &
            error stop "Incomplete initial Hamiltonian eigenpairs"
        if (.not. all(ieee_is_finite(eigenvalues(:found_eigenvector_count))) .or. &
            .not. all(ieee_is_finite(eigenvectors))) error stop "Nonfinite initial Hamiltonian eigenpairs"

        start_vectors_and_eigenvalues(:csf_count*requested_eigenvector_count) = 0.0_real64

        do column_index = 1, requested_eigenvector_count
            call dcopy (submatrix_order, eigenvectors(submatrix_order*(column_index-1)+1:submatrix_order*(column_index-1)+ &
                & (submatrix_order)), 1, start_vectors_and_eigenvalues(csf_count*(column_index-1)+1), 1)
        end do

        call dcopy (requested_eigenvector_count, eigenvalues, 1, &
            & start_vectors_and_eigenvalues(requested_eigenvector_count*csf_count+1), 1)

        if (associated(packed_submatrix)) then
            deallocate(packed_submatrix)
        else
            write(error_unit,'(a)') "estimate_sparse_initial_basis: packed_submatrix is not allocated"
        end if
        if (associated(eigenvalues)) then
            deallocate(eigenvalues)
        else
            write(error_unit,'(a)') "estimate_sparse_initial_basis: eigenvalues is not allocated"
        end if
        if (associated(eigenvectors)) then
            deallocate(eigenvectors)
        else
            write(error_unit,'(a)') "estimate_sparse_initial_basis: eigenvectors is not allocated"
        end if
        if (associated(real_workspace)) then
            deallocate(real_workspace)
        else
            write(error_unit,'(a)') "estimate_sparse_initial_basis: real_workspace is not allocated"
        end if
        if (associated(integer_workspace)) then
            deallocate(integer_workspace)
        else
            write(error_unit,'(a)') "estimate_sparse_initial_basis: integer_workspace is not allocated"
        end if
        if (associated(failed_eigenvector_indices)) then
            deallocate(failed_eigenvector_indices)
        else
            write(error_unit,'(a)') "estimate_sparse_initial_basis: failed_eigenvector_indices is not allocated"
        end if

        return
    end subroutine estimate_sparse_initial_basis
end module sparse_eigensolver_initial_basis
