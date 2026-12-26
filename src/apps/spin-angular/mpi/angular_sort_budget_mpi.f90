! Coordinate once before entering the unequal local pair loops.
module angular_sort_budget_mpi
    use mpi_f08, only: mpi_comm
    use angular_sort_budget, only: sort_limits, sort_policy, report_policy, channel_capacity
    implicit none (type, external)
    private
    public :: plan_sort_budget, plan_mpi_merge
contains
    subroutine plan_sort_budget(domain,mode,policy,block_index,channels,rank,ranks,csfs,local_ranks,capacity,prefix,applied)
        use angular_sort_budget, only: slot_bytes, block_workspace
        use mpi_f08, only: mpi_comm_null, operator(==)
        use mpi_io_errors, only: fail_input_io_mpi
        use iso_fortran_env, only: int64, error_unit
        use memory_budget, only: remaining, unlimited, unknown
        use memory_settings, only: auto_policy, slurm_baseline
        use memory_snapshot, only: snapshot, group_identity, sample_memory, observation
        use mpi_memory_budget, only: memory_request, memory_grant, coordinate_memory
        use mpi_shared_csf_descriptors, only: resident_csf_bytes
        type(mpi_comm), intent(in) :: domain
        type(sort_policy), intent(in) :: policy
        type(sort_limits) :: limits
        type(sort_limits), optional, intent(out) :: applied
        integer, intent(in) :: mode,block_index,channels,rank,ranks,csfs,local_ranks
        integer, intent(out) :: capacity
        character(*), optional, intent(in) :: prefix
        integer :: columns
        type(snapshot) :: data
        type(group_identity) :: identity
        type(memory_request) :: request
        type(memory_grant) :: advice
        integer(int64) :: address,minimum,grant

        if (domain == mpi_comm_null) then
            capacity = channel_capacity(channels,local_ranks,rank,block_index,policy,limits,unknown)
            if (present(applied)) applied = limits
            return
        end if
        columns = 0
        if (csfs > rank) columns = 1+(csfs-rank-1)/ranks
        call sample_memory(data,prefix=prefix,detail=mode == 2,identity=identity)
        address = remaining(data%address_limit,data%virtual_size)
        minimum = merge(slot_bytes(channels),0_int64,columns > 0)
        request%mandatory = block_workspace(columns)+minimum
        if (policy%mode == auto_policy) request%baseline = remaining(slurm_baseline,minimum)
        if (columns > 0) then
            request%demand = huge(0_int64)-minimum
            if (policy%cap /= unlimited) request%demand = policy%cap-minimum
        end if
        call coordinate_memory(domain,data,identity,request,advice,'sort',block_index)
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
        if (present(applied)) applied = limits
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
    end subroutine
    ! Exactly one common decision after sealing. No MPI calls in the merge
    ! or in the (different length) local channel loops.
    subroutine plan_mpi_merge(domain,policy,plan,prefix)
        use mpi_f08, only: mpi_comm_world,mpi_allreduce,mpi_max,mpi_integer,mpi_success
        use mpi_io_errors, only: fail_input_io_mpi
        use mpi_memory_budget, only: memory_request,memory_grant,coordinate_memory
        use memory_snapshot, only: snapshot,group_identity,sample_memory
        use memory_settings, only: auto_policy,slurm_baseline,memory_report_mode
        use memory_budget, only: remaining
        use angular_merge_budget, only: merge_plan,report_merge
        use iso_fortran_env, only: error_unit
        type(mpi_comm), intent(in) :: domain
        type(sort_policy), intent(in) :: policy
        type(merge_plan), intent(inout) :: plan
        character(*), optional, intent(in) :: prefix
        type(memory_request) :: request
        type(memory_grant) :: grant
        type(snapshot) :: sample
        type(group_identity) :: identity
        integer :: local,decision,status

        local = merge(1,0,plan%refresh)
        if (plan%source == 'cap_shortfall') then
            local = 2
            write(error_unit,'(*(g0))') 'Angular merge rank=',plan%rank,' block=',plan%block, &
                ' deficit_B=',plan%minimum-plan%workspace,' source=cap_shortfall'
        end if
        call mpi_allreduce(local,decision,1,mpi_integer,mpi_max,mpi_comm_world,status)
        if (status /= mpi_success) call fail_input_io_mpi(status,-1,'Agree on merge authorization')
        if (decision == 2) call fail_input_io_mpi(0,-1,'Angular merge exceeds rank cap')
        if (decision == 1) then
            request%pending = plan%pending
            request%mandatory = plan%minimum+plan%io
            request%demand = plan%target-plan%minimum
            if (policy%mode == auto_policy) request%baseline = remaining(slurm_baseline,plan%live+plan%minimum)
            call sample_memory(sample,prefix=prefix,detail=memory_report_mode() == 2,identity=identity)
            call coordinate_memory(domain,sample,identity,request,grant,'merge',plan%block)
            if (grant%deficit > 0) then
                write(error_unit,'(*(g0))') 'Angular merge rank=',plan%rank,' block=',plan%block, &
                    ' job_max_deficit_B=',grant%deficit,' source=',trim(grant%source)
                call fail_input_io_mpi(0,-1,'Insufficient memory for angular merge')
            end if
            if (grant%job_ready) then
                plan%workspace = plan%minimum+grant%elastic
                plan%source = 'renewed'
            else
                plan%source = 'previous_only'
                ! If even one rank lacks a usable fallback, no peer starts
                ! consuming its private runs on an invalid renewal.
                local = merge(1,0,plan%workspace < plan%minimum)
                call mpi_allreduce(local,decision,1,mpi_integer,mpi_max,mpi_comm_world,status)
                if (status /= mpi_success) call fail_input_io_mpi(status,-1,'Agree on merge fallback')
                if (decision /= 0) call fail_input_io_mpi(0,-1,'Insufficient previous merge allowance')
            end if
        end if
        call report_merge(plan)
        if (plan%workspace < plan%minimum) call fail_input_io_mpi(0,-1,'Insufficient merge workspace')
    end subroutine
end module angular_sort_budget_mpi
