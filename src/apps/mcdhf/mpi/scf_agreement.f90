module scf_agreement
    use scf_report, only: report_failure
    implicit none (type, external)
    private
    public :: agree_scf_action
contains
    subroutine agree_scf_action(action, iteration, stage)
        use, intrinsic :: iso_fortran_env, only: error_unit
        use mpi_state, only: mpi_rank, mpi_allreduce, mpi_min, mpi_integer, mpi_comm_world, mpi_success, mpi_barrier
        use mpi_io_errors, only: abort_input_mpi
        integer, intent(in) :: action, iteration
        character(*), intent(in) :: stage
        integer :: bounds(2), status

        call mpi_allreduce([action,-action],bounds,2,mpi_integer,mpi_min,mpi_comm_world,status)
        if (status /= mpi_success) call abort_input_mpi()
        if (bounds(1) >= 0 .and. bounds(1) == -bounds(2)) return
        if (mpi_rank == 0) then
            if (bounds(1) < 0) then
                call report_failure("Invalid "//trim(stage))
                write(error_unit,'(3a,i0)') "SCF stop reason=invalid-",stage," iteration=",iteration
            else
                call report_failure("Inconsistent "//trim(stage))
                write(error_unit,'(3a,i0)') "SCF stop reason=inconsistent-",stage," iteration=",iteration
            end if
            flush(error_unit)
        end if
        ! Let rank zero finish the diagnostic before any worker aborts.
        call mpi_barrier(mpi_comm_world,status)
        call abort_input_mpi()
    end subroutine agree_scf_action
end module scf_agreement
