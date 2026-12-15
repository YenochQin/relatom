! Assemble the leading block from disk, retaining the disk path's LAPACK tolerance.
module initialize_sparse_eigenvectors_interface
    use, intrinsic :: iso_fortran_env, only: real64, int64
    use mpi_state, only: mpi_rank, mpi_process_count
    use mpi_utilities, only: allreduce_mpi_real_sum
    use mpi_initial_eigenvectors, only: allocate_packed, solve_mpi_packed
    use mpi_io_errors, only: fail_input_io_mpi
    use ci_restart_rows, only: begin_restart_block, read_restart_column
    use blas_lapack_interfaces, only: slamch
    implicit none (type, external)
    private
    public :: initialize_sparse_eigenvectors
contains
    subroutine initialize_sparse_eigenvectors(order, n, roots, basis, shift, block_index, diagonal)
        integer, intent(in) :: order, n, roots, block_index
        real(real64), intent(in) :: shift
        real(real64), contiguous, intent(inout) :: basis(:)
        real(real64), allocatable, intent(out) :: diagonal(:)
        real(real64), allocatable :: packed(:), values(:)
        integer, allocatable :: partners(:)
        integer :: column, count, status
        integer(int64) :: offset

        call allocate_packed(order, packed)
        allocate(values(n), partners(n), diagonal(n), stat=status)
        if (status /= 0) call fail_input_io_mpi(status, -1, "CI restart leading block allocation")
        diagonal = 0
        call begin_restart_block(n)
        do column = mpi_rank+1,n,mpi_process_count
            call read_restart_column(column, count, values, partners)
            values(count) = values(count)-shift
            diagonal(column) = values(count)
            if (column > order) cycle
            offset = int(column,int64)*(column-1)/2
            packed(offset+partners(:count)) = values(:count)
        end do
        call allreduce_mpi_real_sum(packed, size(packed))
        call solve_mpi_packed(packed, order, n, 1, roots, real(2*slamch("S"),real64), basis, block_index)
    end subroutine
end module initialize_sparse_eigenvectors_interface
