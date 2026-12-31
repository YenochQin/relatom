! Common runtime settings for host-memory policies. No MPI dependencies.
module memory_settings
    use iso_fortran_env, only: int64, error_unit
    use memory_policy_rules, only: read_policy_mode, read_memory_policy, slurm_cache_share, &
        memory_policy, report_policy, fixed_policy, auto_policy, slurm_baseline, local_capacity, capacity_limit
    use memory_snapshot, only: snapshot, sample_memory, observation, group_usage
    use memory_budget, only: unlimited, unknown, remaining, scope_budget, memory_decision
    use memory_comparison, only: compare_budget, budget_comparison
    use input_error_handling, only: fail_file_io
    implicit none (type, external)
    private
    public :: read_memory_policy, read_policy_mode, observed_room
    public :: slurm_cache_share, validate_memory_options
    public :: memory_policy, report_policy, fixed_policy, auto_policy, slurm_baseline
    public :: growth_room, memory_report_mode
    public :: report_memory_boundary, report_snapshot, report_group
    public :: report_comparison
contains
    subroutine validate_memory_options()
        integer :: mode
        call read_report_setting(mode)
    end subroutine

    subroutine read_report_setting(mode)
        integer, intent(out) :: mode
        character(16) :: setting
        integer :: status
        call get_environment_variable('RELATOM_MEMORY_REPORT',setting,status=status)
        mode = 0
        if (status == 1) return
        if (status /= 0) call fail_file_io('RELATOM_MEMORY_REPORT',status,'Invalid report mode')
        select case(setting)
        case('off')
            return
        case('summary')
            mode = 1
        case('detail')
            mode = 2
        case default
            call fail_file_io('RELATOM_MEMORY_REPORT',0,'Expected off, summary or detail')
        end select
    end subroutine

    integer function memory_report_mode() result(mode)
        call read_report_setting(mode)
    end function

    ! Rank samples and the node leader's grant can observe different page charges.
    subroutine report_group(level,operation,rank,block,depth,scope,members)
        type(group_usage), intent(in) :: level
        character(*), intent(in) :: operation,scope
        integer, intent(in) :: rank,block,depth,members
        if (level%hard < 0 .and. level%high < 0) return
        write(error_unit,'(*(g0))') 'memory stage=cgroup operation=',trim(operation),' rank=',rank, &
            ' block=',block,' scope=',scope,' depth=',depth,' local_ranks=',members, &
            ' max_B=',trim(observation(level%hard)),' high_B=',trim(observation(level%high)), &
            ' current_B=',trim(observation(level%current)),' file_B=',trim(observation(level%file)), &
            ' inactive_file_B=',trim(observation(level%inactive)),' file_dirty_B=',trim(observation(level%dirty)), &
            ' file_writeback_B=',trim(observation(level%writeback)),' clean_B=',trim(observation(level%clean)), &
            ' used_B=',trim(observation(level%used)),' cgroup_B=',trim(observation(remaining(level%hard,level%used))), &
            ' high_remaining_B=',trim(observation(remaining(level%high,level%used))), &
            ' active_file_B=',trim(observation(level%active)),' file_mapped_B=',trim(observation(level%mapped)), &
            ' shmem_B=',trim(observation(level%shmem)),' anon_B=',trim(observation(level%anon))
    end subroutine

    ! Replay one constraint, before any water filling or application fallback.
    ! The domain leader and first local member identify siblings without paths.
    subroutine report_comparison(operation,block,owner,scope,first,members,depth,headroom,pending,delta,raw)
        character(*), intent(in) :: operation,scope
        integer, intent(in) :: block,owner,first,members,depth
        integer(int64), intent(in) :: headroom,pending,delta
        integer(int64), optional, intent(in) :: raw
        integer(int64) :: raw_room
        integer(int64), parameter :: uncertainty = unknown
        type(memory_decision) :: old
        type(budget_comparison) :: candidate

        raw_room = headroom
        if (present(raw)) raw_room = raw
        old = scope_budget(headroom,pending,delta)
        if (headroom == unlimited) old%source = 'unlimited'
        candidate = compare_budget(headroom,pending,delta,uncertainty,scope == 'address_space')
        write(error_unit,'(*(g0))') 'memory stage=budget_comparison operation=',trim(operation),' block=',block, &
            ' owner=',owner,' scope=',trim(scope),' first_local_rank=',first,' local_ranks=',members,' depth=',depth, &
            ' raw_room_B=',trim(observation(raw_room)),' headroom_B=',trim(observation(headroom)), &
            ' pending_B=',trim(observation(pending)),' delta_B=',trim(observation(delta)), &
            ' old_source=',trim(old%source),' old_reserve_B=',trim(observation(old%reserve)), &
            ' old_deficit_B=',trim(observation(old%deficit)),' old_elastic_B=',trim(observation(old%elastic)), &
            ' minimum_gap_B=',trim(observation(candidate%minimum_gap)),' margin_B=',trim(observation(candidate%margin)), &
            ' uncertainty_B=',trim(observation(uncertainty)),' candidate_gap_B=',trim(observation(candidate%gap)), &
            ' candidate=',trim(candidate%status)
    end subroutine

    subroutine report_serial_constraints(data,operation,block,rank,delta)
        type(snapshot), intent(in) :: data
        character(*), intent(in) :: operation
        integer, intent(in) :: block,rank
        integer(int64), intent(in) :: delta
        integer :: depth
        logical :: reported
        integer(int64) :: room

        call report_comparison(operation,block,rank,'host',0,1,0,data%available,0_int64,delta)
        call report_comparison(operation,block,rank,'address_space',0,1,0, &
            remaining(data%address_limit,data%virtual_size),0_int64,delta)
        reported = .false.
        if (allocated(data%levels)) then
            do depth = ubound(data%levels,1),0,-1
                associate(level => data%levels(depth))
                    if (level%hard == unknown) cycle
                    room = remaining(level%hard,level%used)
                    call report_comparison(operation,block,rank,'cgroup',0,1,depth,room,0_int64,delta, &
                        remaining(level%hard,level%current))
                    if (room == data%cgroup) reported = .true.
                end associate
            end do
        end if
        if (.not. reported) &
            call report_comparison(operation,block,rank,'cgroup_summary',0,1,0,data%cgroup,0_int64,delta,unknown)
        if (data%scheduled) call report_comparison(operation,block,rank,'slurm',0,1,0,unknown,0_int64,delta)
    end subroutine

    ! Observation only. Do not refresh an allowance, or enter a collective,
    ! at a rank-local lifecycle boundary.
    subroutine report_memory_boundary(operation,rank,block)
        character(*), intent(in) :: operation
        integer, intent(in) :: rank,block
        type(snapshot) :: data
        if (memory_report_mode() /= 2) return
        call sample_memory(data,detail=.true.)
        call report_snapshot(data,operation,rank,block)
    end subroutine

    subroutine report_snapshot(data,operation,rank,block)
        type(snapshot), intent(in) :: data
        character(*), intent(in) :: operation
        integer, intent(in) :: rank,block
        integer(int64) :: rate
        integer :: depth
        call system_clock(count_rate=rate)
        write(error_unit,'(*(g0))') 'memory detail rank=',rank,' block=',block,' operation=',trim(operation), &
            ' ticks=',trim(observation(data%ticks)),' ticks_per_s=',rate,' total_B=',trim(observation(data%total)), &
            ' host_B=',trim(observation(data%available)),' cgroup_B=',trim(observation(data%cgroup)), &
            ' VmSize_B=',trim(observation(data%virtual_size)),' limit_B=',trim(observation(data%address_limit)), &
            ' RSS_B=',trim(observation(data%rss)),' peak_RSS_B=',trim(observation(data%peak_rss)), &
            ' RssAnon_B=',trim(observation(data%rss_anon)),' read_B=',trim(observation(data%read_bytes)), &
            ' write_B=',trim(observation(data%write_bytes)), &
            ' PSS_B=',trim(observation(data%pss)),' high_remaining_B=',trim(observation(data%high)), &
            ' high_events=',trim(observation(data%high_events)),' oom_events=',trim(observation(data%oom_events))
        if (allocated(data%levels)) then
            do depth = ubound(data%levels,1),0,-1
                call report_group(data%levels(depth),operation,rank,block,depth,'local',1)
            end do
        end if
    end subroutine

    ! A fresh local sample can only reduce a grant, never enlarge it.
    integer(int64) function growth_room(pressure,shared_ranks,prefix) result(bytes)
        logical, optional, intent(in) :: pressure
        integer, optional, intent(in) :: shared_ranks
        character(*), optional, intent(in) :: prefix
        bytes = observed_room(pressure,shared_ranks=shared_ranks,prefix=prefix)
    end function

    integer(int64) function observed_room(pressure,source,prefix,operation,block,rank,shared_ranks,cache_workspace, &
            mandatory) result(bytes)
        logical, optional, intent(in) :: pressure
        character(*), optional, intent(out) :: source
        character(*), optional, intent(in) :: prefix,operation
        integer, optional, intent(in) :: block,rank,shared_ranks
        integer(int64), optional, intent(in) :: cache_workspace,mandatory
        integer :: reporter
        logical :: detail
        type(capacity_limit) :: limit
        character(24), parameter :: origins(*) = [character(24) :: "host","cgroup","high","address_space", &
            "slurm_baseline","unknown_headroom"]
        integer :: members
        type(snapshot) :: data
        logical :: recheck
        detail = .false.
        if (present(operation) .and. present(block)) detail = memory_report_mode() == 2
        call sample_memory(data,prefix=prefix,detail=detail)
        if (detail) then
            reporter = 0
            if (present(rank)) reporter = rank
            call report_snapshot(data,operation,reporter,block)
            if (present(mandatory)) call report_serial_constraints(data,operation,block,reporter,mandatory)
        end if
        members = 1
        if (present(shared_ranks)) members = shared_ranks
        recheck = .false.
        if (present(pressure)) recheck = pressure
        limit = local_capacity(data%resource_limits,members,recheck,cache_workspace)
        bytes = limit%bytes
        if (present(source)) source = origins(limit%binding)
    end function

end module memory_settings
