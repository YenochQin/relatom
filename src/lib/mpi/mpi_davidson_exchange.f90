module mpi_davidson_exchange
    use iso_fortran_env, only: int64, real64
    use mpi_state, only: mpi_comm_world, mpi_bcast, mpi_double_precision, mpi_success
    use mpi_io_errors, only: fail_input_io_mpi
    use mpi_element_counts, only: max_mpi_count, checked_mpi_count
    implicit none (type, external)
    private
    public :: broadcast_values, broadcast_chunks, check_mpi
contains
    subroutine check_mpi(status, operation)
        integer, intent(in) :: status
        character(*), intent(in) :: operation
        if (status /= mpi_success) call fail_input_io_mpi(status, -1, operation)
    end subroutine

    subroutine broadcast_values(values,count)
        integer(int64), intent(in) :: count
        real(real64), intent(inout) :: values(*)
        call broadcast_chunks(values,count,max_mpi_count)
    end subroutine

    subroutine broadcast_chunks(values, count, capacity)
        integer(int64), intent(in) :: count
        integer(int64), intent(in) :: capacity
        real(real64), intent(inout) :: values(*)
        integer(int64) :: offset
        integer :: chunk, status

        ! Each real64 value occupies eight bytes. Keep the byte count representable.
        if (count < 0 .or. count > shiftr(huge(count),3)) &
            call fail_input_io_mpi(0, -1, "Davidson transfer byte count")
        if (capacity <= 0) call fail_input_io_mpi(0, -1, "Davidson transfer chunk size")
        offset = 0
        do while (offset < count)
            chunk = checked_mpi_count(min(count-offset, capacity), "Davidson broadcast")
            call mpi_bcast(values(offset+1:offset+chunk), chunk, mpi_double_precision, 0, mpi_comm_world, status)
            call check_mpi(status, "Davidson broadcast")
            offset = offset + chunk
        end do
    end subroutine
end module mpi_davidson_exchange
