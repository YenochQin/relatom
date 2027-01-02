module mpi_relativity
    use, intrinsic :: iso_fortran_env, only: int64
    use mpi_state, only: mpi_bcast, mpi_allreduce, mpi_comm_world, mpi_integer8, mpi_logical, mpi_lor
    use mpi_io_errors, only: check_mpi_status, fail_input_io_mpi
    use relativistic_parameters, only: relativity
    implicit none (type, external)
    private
    public :: verify_relativity
contains
    subroutine verify_relativity()
        integer(int64) :: local(size(relativity%bit_pattern())), reference(size(relativity%bit_pattern()))
        integer :: status
        logical :: mismatch

        local = relativity%bit_pattern()
        reference = local
        call mpi_bcast(reference, size(reference), mpi_integer8, 0, mpi_comm_world, status)
        call check_mpi_status(status, "Broadcasting relativistic parameters")
        call mpi_allreduce(any(reference /= local), mismatch, 1, mpi_logical, mpi_lor, mpi_comm_world, status)
        call check_mpi_status(status, "Checking relativistic parameters")
        if (mismatch) call fail_input_io_mpi(0, -1, "Relativistic parameters differ across ranks")
    end subroutine
end module mpi_relativity
