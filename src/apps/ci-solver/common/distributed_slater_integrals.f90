! Shares the Slater integral cache and counts each rank's share of integral evaluations.
module distributed_slater_integrals
    ! Module dependencies
    use, intrinsic :: iso_fortran_env, only: real64, int64
    implicit none (type, external)

    ! Module interface
    private :: real64, int64, count_default, count_wide

    interface rk_local_count
        module procedure count_default, count_wide
    end interface

    ! Module state
    integer, pointer :: local_slater_integral_indices(:) => null()
    real(real64), pointer :: local_slater_integral_values(:) => null()

contains

    ! Slater integral tabulation assigns one-based entry i to rank mod(i, mpi_process_count).
    pure integer function count_default(integral_count,mpi_rank,mpi_process_count)
        integer, intent(in) :: integral_count, mpi_rank, mpi_process_count
        count_default = int(count_wide(int(integral_count,int64),mpi_rank,mpi_process_count))
    end function

    pure integer(int64) function count_wide(integral_count, mpi_rank, mpi_process_count) result(local_integral_count)
        integer(int64), intent(in) :: integral_count
        integer, intent(in) :: mpi_rank, mpi_process_count
        if (integral_count < 0 .or. mpi_process_count < 1) error stop "RK_LOCAL_COUNT: invalid rank layout"
        if (mpi_rank < 0 .or. mpi_rank >= mpi_process_count) error stop "RK_LOCAL_COUNT: invalid rank layout"
        local_integral_count = integral_count/mpi_process_count
        if (mpi_rank > 0 .and. mpi_rank <= mod(integral_count, int(mpi_process_count,int64))) &
            local_integral_count = local_integral_count + 1
    end function count_wide
end module distributed_slater_integrals
