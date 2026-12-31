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
        if (domain /= mpi_comm_null) call sample_memory(data,identity=identity)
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
        call coordinate_memory(domain,data,identity,request,advice)
        grant = granted_bytes(policy,block_index,channels,rank,minimum,advice)
        call plan_channel_budget(channels,local_ranks,rank,block_index,policy,limits,grant)
    end subroutine
end module angular_sort_budget_mpi
