! Extract leading columns from the rank-local packed matrix.
module initialize_dense_eigenvectors_interface
    use, intrinsic :: iso_fortran_env, only: real64, int64
    use mpi_state, only: mpi_rank, mpi_process_count
    use mpi_utilities, only: allreduce_mpi_real_sum
    use mpi_initial_eigenvectors, only: allocate_packed, solve_mpi_packed
    use blas_lapack_interfaces, only: slamch
    implicit none (type, external)
    private
    public :: initialize_dense_eigenvectors
contains
    subroutine initialize_dense_eigenvectors(order, n, roots, basis, matrix, block_index)
        integer, intent(in) :: order, n, roots, block_index
        real(real64), contiguous, intent(inout) :: basis(:)
        real(real64), intent(in) :: matrix(:)
        real(real64), allocatable :: packed(:)
        integer(int64) :: local_offset, offset
        integer :: column

        call allocate_packed(order, packed)
        local_offset = 0
        do column = mpi_rank+1,order,mpi_process_count
            offset = int(column,int64)*(column-1)/2
            packed(offset+1:offset+column) = matrix(local_offset+1:local_offset+column)
            local_offset = local_offset + column
        end do
        call allreduce_mpi_real_sum(packed, size(packed))
        call solve_mpi_packed(packed, order, n, 1, roots, real(2*slamch("S"),real64), basis, block_index)
    end subroutine
end module initialize_dense_eigenvectors_interface
