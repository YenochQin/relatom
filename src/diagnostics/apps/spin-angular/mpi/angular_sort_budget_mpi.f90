! Coordinate once before entering the unequal local pair loops.
module angular_sort_budget_mpi
    use mpi_f08, only: mpi_comm
    use angular_sort_budget, only: sort_limits, sort_policy, plan_channel_budget
    use mpi_f08, only: mpi_comm_null, operator(==), operator(/=)
    use angular_block_request, only: request_block, granted_bytes
    use memory_snapshot, only: snapshot, group_identity, sample_memory
    use memory_budget, only: unknown
    use mpi_memory_budget, only: memory_request, memory_grant, coordinate_memory
    use iso_fortran_env, only: int64
    use iso_fortran_env, only: error_unit
    use memory_budget, only: remaining
    use angular_sort_budget, only: capacity_for_bytes
    use mpi_shared_csf_descriptors, only: resident_csf_bytes
    use memory_settings, only: memory_report_mode
    use memory_snapshot, only: observation
    implicit none (type, external)
    private
    public :: plan_sort_budget, plan_sampled_budget
contains
    subroutine plan_sort_budget(domain,policy,block_index,channels,rank,ranks,csfs,local_ranks,applied)
        type(mpi_comm), intent(in) :: domain
        type(sort_policy), intent(in) :: policy
        integer, intent(in) :: block_index,channels,rank,ranks,csfs,local_ranks
        type(sort_limits), intent(out) :: applied
        type(snapshot) :: data
        type(group_identity) :: identity
        if (domain /= mpi_comm_null) call sample_memory(data,identity=identity,detail=memory_report_mode()==2)
        call plan_sampled_budget(domain,policy,block_index,channels,rank,ranks,csfs,local_ranks,data,identity,applied)
    end subroutine

    subroutine plan_sampled_budget(domain,policy,block_index,channels,rank,ranks,csfs,local_ranks,data,identity,limits)
        type(mpi_comm), intent(in) :: domain
        type(sort_policy), intent(in) :: policy
        type(sort_limits), intent(out) :: limits
        integer, intent(in) :: block_index,channels,rank,ranks,csfs,local_ranks
        type(snapshot), intent(in) :: data
        type(group_identity), intent(in) :: identity
        type(memory_request) :: request
        type(memory_grant) :: advice
        integer(int64) :: minimum,grant

        if (domain == mpi_comm_null) then
            call plan_channel_budget(channels,local_ranks,rank,block_index,policy,limits,unknown)
            return
        end if
        call request_block(policy,channels,rank,ranks,csfs,request,minimum)
        call coordinate_memory(domain,data,identity,request,advice,'sort',block_index)
        grant = granted_bytes(policy,block_index,channels,rank,minimum,advice)
        call plan_channel_budget(channels,local_ranks,rank,block_index,policy,limits,grant,source=advice%source)
        if (memory_report_mode() == 0) return
        write(error_unit,'(*(g0))') 'memory stage=sort rank=',rank,' block=',block_index,' local_ranks=',advice%members, &
            ' owner=',advice%owner,' resident_csf_B=',resident_csf_bytes(),' ready=',advice%job_ready, &
            ' legacy_headroom_B=',trim(observation(limits%legacy)),' applied_B=',limits%applied, &
            ' applied_source=',trim(limits%source),' host_B=',trim(observation(advice%host_free)), &
            ' shared_reserve_B=',trim(observation(advice%host_reserve)), &
            ' cgroup_B=',trim(observation(advice%shared_free)), &
            ' address_B=',trim(observation(remaining(data%address_limit,data%virtual_size))), &
            ' slurm_quota_B=',trim(observation(data%quota)),' slurm_scope=',trim(data%quota_scope), &
            ' quota_usage=unknown cap_B=',trim(observation(policy%cap)),' job_max_deficit_B=',advice%deficit, &
            ' mandatory_B=',request%mandatory,' channel_capacity=',capacity_for_bytes(channels,limits%applied), &
            ' suggested_ceiling_B=',trim(observation(grant)),' source=',trim(advice%source)
    end subroutine
end module angular_sort_budget_mpi
