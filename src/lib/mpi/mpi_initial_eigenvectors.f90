! Assemble a leading principal submatrix collectively, then solve it once.
module mpi_initial_eigenvectors
    use, intrinsic :: iso_fortran_env, only: real64, int64, error_unit
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use mpi_state, only: mpi_rank, mpi_process_count, mpi_bcast, mpi_integer, mpi_comm_world
    use mpi_utilities, only: allreduce_mpi_real_sum
    use mpi_io_errors, only: fail_input_io_mpi, abort_input_mpi
    use mpi_davidson_exchange, only: check_mpi, broadcast_values
    use blas_lapack_interfaces, only: dspevx, dlamch
    implicit none (type, external)
    private
    public :: estimate_mpi_initial_eigenvectors, solve_mpi_packed, allocate_packed, assemble_sparse_submatrix, solve_local_packed
contains
    subroutine allocate_packed(order, packed)
        integer, intent(in) :: order
        real(real64), allocatable, intent(out) :: packed(:)
        integer(int64) :: length
        integer :: status
        length = int(order,int64)*(order+1_int64)/2
        if (order < 1 .or. length > huge(0)) call fail_input_io_mpi(0, -1, "Invalid packed Hamiltonian order")
        allocate(packed(length), stat=status)
        if (status /= 0) call fail_input_io_mpi(status, -1, "Allocating packed Hamiltonian")
        packed = 0
    end subroutine

    subroutine assemble_sparse_submatrix(order, values, ends, partners, packed)
        integer, intent(in) :: order, partners(:)
        integer(int64), intent(in) :: ends(0:)
        real(real64), intent(in) :: values(:)
        real(real64), allocatable, intent(out) :: packed(:)
        integer(int64) :: previous, entry, offset
        integer :: column

        call allocate_packed(order, packed)
        previous = 0
        do column = mpi_rank+1, order, mpi_process_count
            offset = int(column,int64)*(column-1)/2
            if (ends(column) <= previous .or. ends(column) > min(size(values,kind=int64),size(partners,kind=int64))) &
                call fail_input_io_mpi(0, -1, "Invalid leading Hamiltonian segment")
            do entry = previous+1, ends(column)
                if (partners(entry) < 1 .or. partners(entry) > column) &
                    call fail_input_io_mpi(0, -1, "Invalid leading Hamiltonian partner")
                packed(offset+partners(entry)) = values(entry)
            end do
            previous = ends(column)
        end do
        call allreduce_mpi_real_sum(packed, size(packed))
    end subroutine

    subroutine estimate_mpi_initial_eigenvectors(submatrix_order_limit, csf_count, initial_vector_count, basis_vectors, &
        hamiltonian_values, stored_segment_end_offsets, matrix_partner_indices, block_index)
        integer, intent(in) :: submatrix_order_limit, csf_count, initial_vector_count
        integer(int64), intent(in) :: stored_segment_end_offsets(0:)
        integer, intent(in) :: matrix_partner_indices(:)
        real(real64), contiguous, intent(inout) :: basis_vectors(:)
        real(real64), intent(in) :: hamiltonian_values(:)
        integer, optional, intent(in) :: block_index
        real(real64), allocatable :: packed(:)
        integer :: order

        order = min(submatrix_order_limit, csf_count)
        call assemble_sparse_submatrix(order, hamiltonian_values, stored_segment_end_offsets, matrix_partner_indices, packed)
        call solve_mpi_packed(packed, order, csf_count, 1, initial_vector_count, 2*dlamch("S"), basis_vectors, block_index)
    end subroutine

    ! For iterative callers only the owner consumes the estimate. Direct solves
    ! and callers using the original interface need the complete result everywhere.
    subroutine solve_mpi_packed(packed, order, n, first, count, tolerance, basis, block_index)
        integer, intent(in) :: order, n, first, count
        integer, optional, intent(in) :: block_index
        real(real64), intent(in) :: tolerance
        real(real64), contiguous, intent(inout) :: packed(:), basis(:)
        integer :: result(2), status, block_number
        integer(int64) :: length

        length = (int(n,int64)+1)*count
        if (order <= 0 .or. size(packed,kind=int64) /= int(order,int64)*(order+1_int64)/2 .or. &
            length > huge(0)) call fail_input_io_mpi(0,-1,"Invalid Hamiltonian packed dimensions")
        if (length > size(basis,kind=int64) .or. order > n .or. first < 1 .or. count < 1 .or. count > order-first+1) &
            call fail_input_io_mpi(0, -1, "Invalid Hamiltonian initial root interval or workspace")
        ! Emit the original status before workers can react to the failure.
        if (mpi_rank == 0) then
            call solve_local_packed(packed, order, n, first, count, tolerance, basis, result)
            if (result(1) /= 0 .or. result(2) /= count) then
                block_number = 0
                if (present(block_index)) block_number = block_index
                write(error_unit,'(a,i0,3(a,i0))') "Davidson initial DSPEVX block=", block_number, " status=", result(1), &
                    " computed=", result(2), " expected=", count
                flush(error_unit)
            end if
        end if
        call mpi_bcast(result, 2, mpi_integer, 0, mpi_comm_world, status)
        call check_mpi(status, "Davidson initial estimate status")
        if (result(1) /= 0 .or. result(2) /= count) then
            call abort_input_mpi()
            return
        end if
        if (order == n .or. .not. present(block_index)) call broadcast_values(basis, length)
    end subroutine

    subroutine solve_local_packed(packed, order, n, first, count, tolerance, basis, result)
        integer, intent(in) :: order, n, first, count
        real(real64), intent(in) :: tolerance
        real(real64), contiguous, intent(inout) :: packed(:), basis(:)
        integer, intent(out) :: result(2)
        real(real64), allocatable :: values(:), vectors(:,:), work(:)
        integer, allocatable :: indices(:), failed(:)
        integer :: column, offset, status

        result = [-1002,0]
        if (.not. all(ieee_is_finite(packed))) return
        allocate(values(order), vectors(order,count), work(8*order), indices(5*order), failed(order), stat=status)
        if (status /= 0) then
            result(1) = -1005
            return
        end if
        call dspevx("V", "I", "U", order, packed, -1.0_real64, -1.0_real64, first, first+count-1, tolerance, &
            result(2), values, vectors, order, work, indices, failed, result(1))
        if (result(1) /= 0 .or. result(2) /= count) return
        if (.not. all(ieee_is_finite(values(:count))) .or. .not. all(ieee_is_finite(vectors))) then
            result(1) = -1002
            return
        end if
        do column = 1, count
            offset = n*(column-1)
            basis(offset+1:offset+order) = vectors(:,column)
            basis(offset+order+1:offset+n) = 0
        end do
        basis(n*count+1:(n+1)*count) = values(:count)
    end subroutine
end module mpi_initial_eigenvectors
