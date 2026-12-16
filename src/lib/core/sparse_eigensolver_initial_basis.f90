! Diagonalize the leading Hamiltonian submatrix to supply starting vectors and eigenvalues.
module sparse_eigensolver_initial_basis
    implicit none (type, external)

    ! Module interface
    private
    public :: estimate_sparse_initial_basis, solve_serial_packed
contains
    subroutine estimate_sparse_initial_basis(maximum_submatrix_order, csf_count, requested_eigenvector_count, &
        & start_vectors_and_eigenvalues, &
        & sparse_matrix_values, column_end_offsets, row_indices)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64, int64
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
        integer :: submatrix_order, column_index, packed_column_offset
        real(real64), allocatable :: packed_submatrix(:)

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

        call solve_serial_packed(packed_submatrix,submatrix_order,csf_count,1,requested_eigenvector_count, &
            0.0_real64,start_vectors_and_eigenvalues)
    end subroutine estimate_sparse_initial_basis

    ! DSPEVX overwrites the packed triangle. Publish only a complete, finite
    ! interval, with zero padding from the leading block to the full CSF basis.
    subroutine solve_serial_packed(packed, order, n, first, count, tolerance, basis)
        use, intrinsic :: iso_fortran_env, only: real64, error_unit
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
        use blas_lapack_interfaces, only: dspevx
        implicit none (type, external)
        integer, intent(in) :: order, n, first, count
        real(real64), intent(in) :: tolerance
        real(real64), intent(inout) :: packed(:)
        real(real64), intent(out) :: basis(*)
        real(real64), allocatable :: values(:), vectors(:,:), work(:)
        integer, allocatable :: indices(:), failed(:)
        integer :: computed, status, column, offset

        if (order < 1 .or. order > n .or. first < 1 .or. count < 1 .or. count > order-first+1) &
            error stop "Invalid initial Hamiltonian root interval"
        if (.not. all(ieee_is_finite(packed))) error stop "Nonfinite initial Hamiltonian"
        allocate(values(order),vectors(order,count),work(8*order),indices(5*order),failed(order),stat=status)
        if (status /= 0) error stop "Cannot allocate initial eigensolver workspace"
        call dspevx("V","I","U",order,packed,-1.0_real64,-1.0_real64,first,first+count-1,tolerance, &
            computed,values,vectors,order,work,indices,failed,status)
        if (status /= 0) then
            write(error_unit,'(a,i0)') "Initial Hamiltonian DSPEVX failed, status=",status
            error stop 1
        end if
        if (computed /= count) error stop "Incomplete initial Hamiltonian eigenpairs"
        if (.not. all(ieee_is_finite(values(:count))) .or. .not. all(ieee_is_finite(vectors))) &
            error stop "Nonfinite initial Hamiltonian eigenpairs"
        do column = 1,count
            offset = (column-1)*n
            basis(offset+1:offset+order) = vectors(:,column)
            basis(offset+order+1:offset+n) = 0.0_real64
        end do
        basis(n*count+1:(n+1)*count) = values(:count)
    end subroutine solve_serial_packed
end module sparse_eigensolver_initial_basis
