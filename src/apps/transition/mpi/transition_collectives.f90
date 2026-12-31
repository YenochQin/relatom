module transition_collectives
    use iso_fortran_env, only: int64
    use mpi_f08, only: mpi_comm_world
    use mpi_state, only: mpi_rank
    use mpi_io_errors, only: check_mpi_status
    implicit none (type, external)
    private
    public :: agree_stage, confirm_multipoles, collect_angular_sort_counts, sum_transition_amplitudes
contains
    subroutine agree_stage(success)
        use mpi_f08, only: mpi_allreduce, mpi_logical, mpi_land
        logical, intent(inout) :: success
        logical :: ready
        integer :: status

        call mpi_allreduce(success,ready,1,mpi_logical,mpi_land,mpi_comm_world,status)
        call check_mpi_status(status,"Transition stage agreement")
        success = ready
    end subroutine agree_stage

    ! All ranks received the same ordered requests. Verify the directory decisions
    ! in that order before any rank probes its own cache.
    subroutine confirm_multipoles(selection)
        use mpi_f08, only: mpi_allreduce, mpi_min, mpi_max, mpi_success, mpi_integer
        use mpi_io_errors, only: fail_input_io_mpi
        integer, intent(in) :: selection(:)
        integer :: lowest(size(selection)), highest(size(selection)), status

        call mpi_allreduce(selection,lowest,size(selection),mpi_integer,mpi_min,mpi_comm_world,status)
        if (status /= mpi_success) call fail_input_io_mpi(status,0,"Transition selection minimum")
        call mpi_allreduce(selection,highest,size(selection),mpi_integer,mpi_max,mpi_comm_world,status)
        if (status /= mpi_success) call fail_input_io_mpi(status,0,"Transition selection maximum")
        if (any(lowest /= highest)) call fail_input_io_mpi(1,0,"Inconsistent transition selections")
    end subroutine confirm_multipoles

    subroutine collect_angular_sort_counts(counts)
        use mpi_f08, only: mpi_comm_world, mpi_integer8, mpi_reduce, mpi_success, mpi_sum
        use mpi_io_errors, only: fail_input_io_mpi

        integer(int64), intent(inout) :: counts(:)
        integer(int64) :: global_counts(size(counts))
        integer :: reduction_status

        call mpi_reduce(counts, global_counts, size(counts), mpi_integer8, mpi_sum, 0, mpi_comm_world, reduction_status)
        if (reduction_status /= mpi_success) call fail_input_io_mpi(reduction_status, 0, &
            "transition angular sort summary reduction")
        if (mpi_rank == 0) counts = global_counts
    end subroutine collect_angular_sort_counts

    subroutine sum_transition_amplitudes(primary_amplitude, babushkin_amplitude)
        use, intrinsic :: iso_fortran_env, only: real64
        use mpi_state, only: mpi_allreduce, mpi_comm_world, mpi_double_precision, mpi_error_code, mpi_sum
        real(real64), intent(inout) :: primary_amplitude, babushkin_amplitude
        real(real64) :: local_primary_amplitude, local_babushkin_amplitude
        local_primary_amplitude = primary_amplitude
        local_babushkin_amplitude = babushkin_amplitude
        call mpi_allreduce(local_primary_amplitude, primary_amplitude, 1, mpi_double_precision, mpi_sum, mpi_comm_world, &
            & mpi_error_code)
        call check_mpi_status(mpi_error_code,"allreduce local_primary_amplitude")
        call mpi_allreduce(local_babushkin_amplitude, babushkin_amplitude, 1, mpi_double_precision, mpi_sum, mpi_comm_world, &
            & mpi_error_code)
        call check_mpi_status(mpi_error_code,"allreduce local_babushkin_amplitude")
    end subroutine sum_transition_amplitudes
end module transition_collectives
