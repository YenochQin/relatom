! Coordinate once before entering the unequal local pair loops.
module angular_sort_budget_mpi
    use mpi_f08, only: mpi_comm
    use angular_sort_budget, only: sort_limits, sort_policy, report_policy, channel_capacity
    implicit none (type, external)
    private
    public :: plan_sort_budget
contains
    subroutine plan_sort_budget(domain,mode,policy,block_index,channels,rank,ranks,csfs,local_ranks,capacity)
        use angular_sort_budget, only: slot_bytes, block_workspace
        use mpi_f08, only: mpi_comm_null, operator(==)
        use mpi_io_errors, only: fail_input_io_mpi
        use iso_fortran_env, only: int64, error_unit
        use memory_budget, only: remaining, unlimited, unknown
        use memory_snapshot, only: snapshot, group_identity, sample_memory, observation
        use mpi_memory_budget, only: memory_request, memory_grant, coordinate_memory
        use mpi_shared_csf_descriptors, only: resident_csf_bytes
        type(mpi_comm), intent(in) :: domain
        type(sort_policy), intent(in) :: policy
        type(sort_limits) :: limits
        integer, intent(in) :: mode,block_index,channels,rank,ranks,csfs,local_ranks
        integer, intent(out) :: capacity
        integer :: columns
        type(snapshot) :: data
        type(group_identity) :: identity
        type(memory_request) :: request
        type(memory_grant) :: advice
        integer(int64) :: address,minimum,grant

        if (domain == mpi_comm_null) then
            capacity = channel_capacity(channels,local_ranks,rank,block_index,policy,limits,unknown)
            return
        end if
        columns = 0
        if (csfs > rank) columns = 1+(csfs-rank-1)/ranks
        call sample_memory(data,detail=mode == 2,identity=identity)
        address = remaining(data%address_limit,data%virtual_size)
        minimum = merge(slot_bytes(channels),0_int64,columns > 0)
        request%mandatory = block_workspace(columns)+minimum
        if (columns > 0) then
            request%demand = huge(0_int64)-minimum
            if (policy%cap /= unlimited) request%demand = policy%cap-minimum
        end if
        call coordinate_memory(domain,data,identity,request,advice)
        grant = unknown
        if (advice%job_ready) grant = advice%elastic+minimum
        if (advice%deficit > 0 .and. policy%mode /= report_policy) then
            write(error_unit,'(*(g0))') 'Angular sort rank=',rank,' block=',block_index, &
                ' job_max_deficit_B=',advice%deficit,' source=',trim(advice%source)
            call fail_input_io_mpi(0,-1,'Insufficient memory for angular block')
        end if
        ! Empty ranks participate in all collectives but never allocate a T/V batch.
        if (columns == 0) grant = slot_bytes(channels)
        capacity = channel_capacity(channels,local_ranks,rank,block_index,policy,limits,grant,advice%source)
        if (mode == 0) return
        write(error_unit,'(*(g0))') 'memory stage=sort rank=',rank,' block=',block_index,' local_ranks=',advice%members, &
            ' owner=',advice%owner,' resident_csf_B=',resident_csf_bytes(),' ready=',advice%job_ready, &
            ' legacy_headroom_B=',trim(observation(limits%legacy)),' applied_B=',limits%applied, &
            ' applied_source=',trim(limits%source),' host_B=',trim(observation(advice%host_free)), &
            ' shared_reserve_B=',trim(observation(advice%host_reserve)), &
            ' cgroup_B=',trim(observation(advice%shared_free)),' address_B=',trim(observation(address)), &
            ' slurm_quota_B=',trim(observation(data%quota)),' slurm_scope=',trim(data%quota_scope), &
            ' quota_usage=unknown cap_B=',trim(observation(policy%cap)),' job_max_deficit_B=',advice%deficit, &
            ' mandatory_B=',request%mandatory,' channel_capacity=',capacity, &
            ' suggested_ceiling_B=',trim(observation(grant)),' source=',trim(advice%source)
        if (mode == 2) write(error_unit,'(*(g0))') 'memory detail rank=',rank,' block=',block_index, &
            ' ticks=',data%ticks,' total_B=',trim(observation(data%total)),' VmSize_B=',trim(observation(data%virtual_size)), &
            ' limit_B=',trim(observation(data%address_limit)),' RSS_B=',trim(observation(data%rss)), &
            ' peak_RSS_B=',trim(observation(data%peak_rss)),' PSS_B=',trim(observation(data%pss)), &
            ' high_remaining_B=',trim(observation(data%high)),' high_events=',trim(observation(data%high_events)), &
            ' oom_events=',trim(observation(data%oom_events))
    end subroutine
end module angular_sort_budget_mpi
