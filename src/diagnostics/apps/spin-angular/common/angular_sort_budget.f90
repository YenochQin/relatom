module angular_sort_budget
    use iso_fortran_env, only: int64
    use angular_sort_policy
    use memory_budget, only: remaining
    use memory_settings, only: observed_room
    use memory_snapshot, only: legacy_sort_headroom
    use iso_fortran_env, only: error_unit
    use memory_budget, only: unknown
    use rangular_profile, only: record_stage,stage_clock
    use memory_settings, only: memory_report_mode, report_snapshot
    use memory_snapshot, only: observation, snapshot, sample_memory
    implicit none (type, external)
    private
    public :: read_sort_policy, plan_channel_budget, slot_bytes, capacity_for_bytes, block_workspace
    public :: sort_policy,auto_policy,fixed_policy,report_policy
    type, public :: sort_limits
        integer(int64) :: applied
        integer(int64) :: legacy=unknown
        character(24) :: source='unknown_headroom'
    end type
contains
    subroutine plan_channel_budget(channels,local_ranks,rank,block_index,policy,limits,grant,columns,source)
        integer, intent(in) :: channels,local_ranks,rank,block_index
        type(sort_policy), intent(in) :: policy
        type(sort_limits), intent(out) :: limits
        integer(int64), optional, intent(in) :: grant
        integer, optional, intent(in) :: columns
        type(channel_budget) :: choice
        integer(int64) :: available,workspace
        character(*), optional, intent(in) :: source
        integer :: capacity
        integer(int64) :: started
        integer :: mode
        type(snapshot) :: data

        mode = memory_report_mode()
        started = stage_clock()
        if (policy%mode == report_policy) then
            limits%legacy = legacy_sort_headroom()
            available = limits%legacy
        else if (present(grant)) then
            available = grant
            if (present(source)) limits%source = source
        else
            workspace = 0
            if (present(columns)) workspace = block_workspace(columns)
            if (policy%mode == auto_policy) then
                available = observed_room(cache_workspace=workspace,operation='sort',block=block_index, &
                    source=limits%source,mandatory=workspace+slot_bytes(channels))
            else
                available = observed_room(operation='sort',block=block_index,mandatory=workspace+slot_bytes(channels))
            end if
            available = remaining(available,workspace)
            if (limits%source /= 'slurm_baseline') limits%source = 'memory_first'
        end if
        choice = choose_budget(channels,local_ranks,rank,block_index,policy,available)
        limits%applied = choice%bytes
        select case(choice%binding)
        case(rank_cap)
            limits%source = 'rank_limit'
        case(fallback)
            limits%source = 'unknown_headroom'
        case(shared_limit)
            limits%source = 'shared_headroom'
        end select
        capacity = capacity_for_bytes(channels,limits%applied)
        call record_stage('sort_channel_capacity',block_index,started,int(capacity,int64),storage=limits%source)
        if (present(grant)) return
        if (mode == 2 .and. policy%mode == report_policy) then
            call sample_memory(data,detail=.true.)
            call report_snapshot(data,'sort',rank,block_index)
        end if
        if (mode > 0) &
            write(error_unit,'(*(g0))') 'memory stage=sort serial block=',block_index,' applied_B=',limits%applied, &
                ' applied_source=',trim(limits%source),' channel_capacity=',capacity,' cap_B=',trim(observation(policy%cap))
    end subroutine
end module angular_sort_budget
