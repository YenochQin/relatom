! Job-wide callbacks have module lifetime, independent of the main program's stack.
module transition_mpi_coordination
    use iso_fortran_env, only: int64
    use mpi_f08, only: mpi_comm
    use mpi_state, only: mpi_rank
    use transition_collectives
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
            flush(error_unit)
            call discard_staging()
            ready = .false.
            call agree_stage(ready)
            call fail_file_io(stage,1,"Cannot authorize transition workspace")
        end if
        granted = advice%elastic
    end subroutine grant_stage

end module transition_mpi_coordination
