! Job-wide callbacks have module lifetime, independent of the main program's stack.
module transition_mpi_coordination
    use iso_fortran_env, only: int64
    use mpi_f08, only: mpi_comm, mpi_comm_world
    use mpi_state, only: mpi_rank
    use mpi_io_errors, only: check_mpi_status
    use mpi_memory_budget, only: open_memory_domain, close_memory_domain
    use memory_settings, only: read_policy_mode, auto_policy, report_policy
    implicit none (type, external)
    private
    public :: open_transition_domain, close_transition_domain, agree_stage, grant_stage
    public :: confirm_multipoles, collect_angular_sort_counts, sum_transition_amplitudes
    type(mpi_comm) :: domain
    integer :: policy, memory_mode
contains
    subroutine open_transition_domain()
        policy = read_policy_mode(auto_policy)
        call open_memory_domain(domain,memory_mode,policy)
    end subroutine open_transition_domain

    subroutine close_transition_domain()
        call close_memory_domain(domain)
    end subroutine close_transition_domain

    subroutine agree_stage(success)
        use mpi_f08, only: mpi_allreduce, mpi_logical, mpi_land
        logical, intent(inout) :: success
        logical :: ready
        integer :: status

        call mpi_allreduce(success,ready,1,mpi_logical,mpi_land,mpi_comm_world,status)
        call check_mpi_status(status,"Transition stage agreement")
        success = ready
    end subroutine agree_stage

    subroutine grant_stage(stage, code, mandatory, demand, granted)
        use iso_fortran_env, only: error_unit
        use input_error_handling, only: fail_file_io, discard_staging
        use memory_snapshot, only: snapshot, group_identity, sample_memory
        use mpi_memory_budget, only: memory_request, memory_grant, coordinate_memory
        character(*), intent(in) :: stage
        integer, intent(in) :: code
        integer(int64), intent(in) :: mandatory, demand
        integer(int64), intent(out) :: granted
        type(snapshot) :: data
        type(group_identity) :: identity
        type(memory_request) :: request
        type(memory_grant) :: advice
        logical :: ready

        granted = demand
        if (policy == report_policy .and. memory_mode == 0) return
        request%mandatory = mandatory
        request%demand = demand
        call sample_memory(data,detail=memory_mode == 2,identity=identity)
        call coordinate_memory(domain,data,identity,request,advice,stage,code)
        if (policy == report_policy) return
        if (.not.advice%job_ready) then
            write(error_unit,'(*(g0))') stage," rank=",mpi_rank," code=",code," mandatory_B=",mandatory, &
                " deficit_B=",advice%deficit," source=",trim(advice%source)
            call discard_staging()
            ready = .false.
            call agree_stage(ready)
            call fail_file_io(stage,1,"Cannot authorize transition workspace")
        end if
        granted = advice%elastic
    end subroutine grant_stage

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
end module transition_mpi_coordination
