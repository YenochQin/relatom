! Diagnostics for batches actually consumed by a distributed operator.
module mpi_davidson_checks
    use, intrinsic :: iso_fortran_env, only: real64, int64, output_unit
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use mpi_state, only: mpi_rank, mpi_process_count, mpi_comm_world, mpi_bcast, mpi_allreduce, mpi_double_precision, &
        mpi_max, mpi_min, mpi_integer8, mpi_logical, mpi_success
    use mpi_io_errors, only: fail_input_io_mpi, abort_input_mpi
    use mpi_element_counts, only: max_mpi_count, checked_mpi_count
    use blas_lapack_interfaces, only: ddot, dsyev
    implicit none (type, external)
    private
    public :: broadcast_values, check_mpi, diagnostics_enabled, compare_batch, basis_errors, spectral_norm
contains
    subroutine check_mpi(status, operation)
        integer, intent(in) :: status
        character(*), intent(in) :: operation
        if (status /= mpi_success) call fail_input_io_mpi(status, -1, operation)
    end subroutine

    logical function diagnostics_enabled() result(enabled)
        character(16) :: setting
        integer :: status
        if (mpi_rank == 0) then
            call get_environment_variable("RELATOM_DAVIDSON_CHECKS", setting, status=status)
            enabled = status == 0 .and. setting == "1"
        end if
        call mpi_bcast(enabled, 1, mpi_logical, 0, mpi_comm_world, status)
        call check_mpi(status, "Davidson diagnostic selection")
    end function

    subroutine broadcast_values(values, count, chunk_limit)
        integer(int64), intent(in) :: count
        integer, optional, intent(in) :: chunk_limit
        real(real64), intent(inout) :: values(*)
        integer(int64) :: offset, capacity
        integer :: chunk, status

        if (count < 0 .or. count > huge(count)/8) call fail_input_io_mpi(0, -1, "Davidson transfer byte count")
        capacity = max_mpi_count
        if (present(chunk_limit)) capacity = min(capacity,int(chunk_limit,int64))
        if (capacity <= 0) call fail_input_io_mpi(0, -1, "Davidson transfer chunk size")
        offset = 0
        do while (offset < count)
            chunk = checked_mpi_count(min(count-offset, capacity), "Davidson broadcast")
            call mpi_bcast(values(offset+1:offset+chunk), chunk, mpi_double_precision, 0, mpi_comm_world, status)
            call check_mpi(status, "Davidson broadcast")
            offset = offset + chunk
        end do
    end subroutine

    ! The reference is copied independently of the distributed input, including on rank zero.
    ! A signed zero can fail the bit comparison even when the norm difference vanishes.
    subroutine compare_batch(n, width, vectors, reference, label, sequence, difference)
        integer, intent(in) :: n, width, sequence
        character(*), intent(in) :: label
        real(real64), intent(in) :: vectors(n,width)
        real(real64), intent(inout) :: reference(n,width)
        real(real64), intent(out) :: difference
        real(real64) :: local_difference
        integer :: row, column, status, bad_rank, bad_column
        integer(int64) :: local_bad, first_bad

        call broadcast_values(reference, int(n,int64)*width)
        local_difference = 0
        local_bad = huge(local_bad)
        do column = 1, width
            do row = 1, n
                if (transfer(vectors(row,column),0_int64) == transfer(reference(row,column),0_int64)) cycle
                local_bad = min(local_bad, int(column-1,int64)*mpi_process_count + mpi_rank)
                exit
            end do
            reference(:,column) = reference(:,column) - vectors(:,column)
            call accumulate_max(local_difference, norm2(reference(:,column)))
        end do
        call mpi_allreduce(local_difference, difference, 1, mpi_double_precision, mpi_max, mpi_comm_world, status)
        call check_mpi(status, "Davidson input difference")
        call mpi_allreduce(local_bad, first_bad, 1, mpi_integer8, mpi_min, mpi_comm_world, status)
        call check_mpi(status, "Davidson bit comparison")
        bad_rank = -1
        bad_column = 0
        if (first_bad /= huge(first_bad)) then
            bad_rank = int(modulo(first_bad,int(mpi_process_count,int64)))
            bad_column = 1 + int(first_bad/mpi_process_count)
        end if
        if (mpi_rank == 0) then
            write(output_unit,'(a,a,2(a,i0),a,es16.7e3,a,l1,2(a,i0))') "Davidson batch ", label, " seq=", sequence, &
                " width=", width, " rank_diff=", difference, " bitwise=", bad_column == 0, &
                " first_mismatch_col=", bad_column, " rank=", bad_rank
            flush(output_unit)
        end if
        if (bad_column /= 0) then
            ! Release all ranks only after the owner has flushed the first mismatch.
            call mpi_bcast(first_bad, 1, mpi_integer8, 0, mpi_comm_world, status)
            call check_mpi(status, "Davidson mismatch status")
            call abort_input_mpi()
        end if
    end subroutine

    ! Compute both orientations independently of the packed symmetric projection.
    subroutine basis_errors(n, columns, first, basis, products, orth_error, skew_error)
        integer, intent(in) :: n, columns, first
        real(real64), intent(in) :: basis(n,columns), products(n,columns)
        real(real64), intent(out) :: orth_error, skew_error
        real(real64) :: overlap, skew
        integer :: column, other

        orth_error = 0
        skew_error = 0
        do column = first, columns
            do other = 1, column
                overlap = ddot(n, basis(:,other), 1, basis(:,column), 1)
                if (other == column) overlap = overlap - 1.0_real64
                call accumulate_max(orth_error, abs(overlap))
                if (other == column) cycle
                skew = ddot(n, basis(:,other), 1, products(:,column), 1) &
                    - ddot(n, basis(:,column), 1, products(:,other), 1)
                call accumulate_max(skew_error, abs(skew))
            end do
        end do
    end subroutine

    subroutine accumulate_max(maximum, value)
        real(real64), intent(inout) :: maximum
        real(real64), intent(in) :: value
        if (.not. ieee_is_finite(value)) call fail_input_io_mpi(0, -1, "Davidson check: nonfinite basis diagnostic")
        maximum = max(maximum, value)
    end subroutine accumulate_max

    ! ||E||_2 = sqrt(lambda_max(E^T E)). Scale before forming the small Gram matrix.
    real(real64) function spectral_norm(difference) result(value)
        real(real64), contiguous, intent(inout) :: difference(:,:)
        real(real64), allocatable :: gram(:,:), eigenvalues(:), work(:)
        integer :: rows, columns, i, j, status
        real(real64) :: scale

        rows = size(difference,1)
        columns = size(difference,2)
        if (.not. all(ieee_is_finite(difference))) call fail_input_io_mpi(0, -1, "Davidson check: nonfinite product")
        if (columns == 1) then
            value = norm2(difference(:,1))
            return
        end if
        scale = maxval(abs(difference))
        value = 0.0_real64
        if (scale <= 0.0_real64) return
        difference = difference / scale
        allocate(gram(columns,columns), eigenvalues(columns), work(3*columns), stat=status)
        if (status /= 0) call fail_input_io_mpi(status,-1,"Davidson cache norm allocation")
        do j = 1, columns
            do i = 1, j
                gram(i,j) = ddot(rows, difference(:,i), 1, difference(:,j), 1)
            end do
        end do
        call dsyev("N", "U", columns, gram, columns, eigenvalues, work, size(work), status)
        if (status /= 0) call fail_input_io_mpi(status, -1, "Davidson check: cache error norm")
        value = scale*sqrt(max(0.0_real64, eigenvalues(columns)))
    end function spectral_norm
end module mpi_davidson_checks
