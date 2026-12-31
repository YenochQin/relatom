module angular_sort_budget
    use iso_fortran_env, only: int64
    use angular_sort_policy
    use memory_budget, only: remaining
    use memory_settings, only: observed_room
    use memory_snapshot, only: legacy_sort_headroom
    implicit none (type, external)
    private
    public :: read_sort_policy, plan_channel_budget, slot_bytes, capacity_for_bytes, block_workspace
    public :: sort_policy,auto_policy,fixed_policy,report_policy
    type, public :: sort_limits
        integer(int64) :: applied
    end type
contains
    subroutine plan_channel_budget(channels,local_ranks,rank,block_index,policy,limits,grant,columns)
        integer, intent(in) :: channels,local_ranks,rank,block_index
        type(sort_policy), intent(in) :: policy
        type(sort_limits), intent(out) :: limits
        integer(int64), optional, intent(in) :: grant
        integer, optional, intent(in) :: columns
        type(channel_budget) :: choice
        integer(int64) :: available,workspace

        if (policy%mode == report_policy) then
            available = legacy_sort_headroom()
        else if (present(grant)) then
            available = grant
        else
            workspace = 0
            if (present(columns)) workspace = block_workspace(columns)
            if (policy%mode == auto_policy) then
                available = observed_room(cache_workspace=workspace)
            else
                available = observed_room()
            end if
            available = remaining(available,workspace)
        end if
        choice = choose_budget(channels,local_ranks,rank,block_index,policy,available)
        limits%applied = choice%bytes
    end subroutine
end module angular_sort_budget
