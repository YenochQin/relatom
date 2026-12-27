! Common runtime settings for host-memory policies. No MPI dependencies.
module memory_settings
    use iso_fortran_env, only: int64, error_unit
    use memory_snapshot, only: snapshot, sample_memory, parse_size, observation, group_usage
    use memory_budget, only: unlimited, unknown, mib, checked_product, checked_add, remaining
    use input_error_handling, only: fail_file_io
    implicit none (type, external)
    private
    public :: read_memory_policy, read_policy_mode, growth_room, observed_room
    public :: report_memory_boundary, memory_report_mode, report_snapshot, report_group, slurm_cache_share
    integer, parameter, public :: report_policy=0, fixed_policy=1, auto_policy=2
    ! The existing per-cache MiB limits can reduce this ceiling, never raise it.
    integer(int64), parameter, public :: slurm_baseline = 64*mib
    type, public :: memory_policy
        integer :: mode = report_policy
        integer(int64) :: cap = unlimited
    end type
contains
    integer function memory_report_mode() result(mode)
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
            ' ticks=',data%ticks,' ticks_per_s=',rate,' total_B=',trim(observation(data%total)), &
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

    integer function read_policy_mode(default_mode) result(mode)
        integer, intent(in) :: default_mode
        integer :: status
        character(32) :: value
        call get_environment_variable('RELATOM_MEMORY_POLICY',value,status=status)
        if (status == 1) then
            mode = default_mode
            return
        end if
        if (status /= 0 .and. status /= 1) call fail_file_io('RELATOM_MEMORY_POLICY',status,'Invalid policy')
        select case(value)
        case('auto')
            mode = auto_policy
        case('fixed')
            mode = fixed_policy
        case('report')
            mode = report_policy
        case default
            call fail_file_io('RELATOM_MEMORY_POLICY',0,'Expected report, fixed or auto')
        end select
    end function

    function read_memory_policy(variable,allow_zero) result(policy)
        logical, intent(in) :: allow_zero
        character(*), intent(in) :: variable
        type(memory_policy) :: policy
        integer :: status
        character(32) :: value
        ! Sorting and contraction caches share a default. Solver enforcement is opt-in.
        policy%mode = read_policy_mode(auto_policy)
        call get_environment_variable(variable,value,status=status)
        if (status == 1) return
        policy%cap = checked_product(parse_size(value),mib)
        if (status /= 0 .or. policy%cap < 0 .or. (policy%cap == 0 .and. .not. allow_zero) .or. &
            verify(trim(value),'0123456789') /= 0) &
            call fail_file_io(variable,status, &
                merge('Expected nonnegative integer MiB','Expected positive integer MiB   ',allow_zero))
    end function

    ! The quota is a ceiling only. Without a same-scope usage observation
    ! it cannot prove free bytes or cause a mandatory shortfall by itself.
    pure integer(int64) function slurm_cache_share(quota,committed,needed,members) result(share)
        integer(int64), intent(in) :: quota,committed,needed
        integer, intent(in) :: members
        share = slurm_baseline
        if (quota > 0) share = min(share,remaining(remaining(quota/2,committed),needed)/members)
    end function

    ! A fresh local sample can only reduce a grant, never enlarge it.
    integer(int64) function growth_room(pressure,shared_ranks,prefix) result(bytes)
        logical, optional, intent(in) :: pressure
        integer, optional, intent(in) :: shared_ranks
        character(*), optional, intent(in) :: prefix
        bytes = observed_room(pressure,shared_ranks=shared_ranks,prefix=prefix)
    end function

    integer(int64) function observed_room(pressure,source,prefix,operation,block,rank,shared_ranks,cache_workspace) result(bytes)
        logical, optional, intent(in) :: pressure
        character(*), optional, intent(out) :: source
        character(*), optional, intent(in) :: prefix,operation
        integer, optional, intent(in) :: block,rank,shared_ranks
        integer(int64), optional, intent(in) :: cache_workspace
        integer :: reporter,members
        type(snapshot) :: data
        integer(int64) :: address
        logical :: detail,recheck,unverified
        character(24) :: limiter
        detail = .false.
        if (present(operation) .and. present(block)) detail = memory_report_mode() == 2
        call sample_memory(data,prefix=prefix,detail=detail)
        if (detail) then
            reporter = 0
            if (present(rank)) reporter = rank
            call report_snapshot(data,operation,reporter,block)
        end if
        members = 1
        if (present(shared_ranks)) members = shared_ranks
        recheck = .false.
        if (present(pressure)) recheck = pressure
        unverified = data%scheduled .and. (data%cgroup == unlimited .or. data%legacy_groups)
        address = remaining(data%address_limit,data%virtual_size)
        bytes = data%available
        limiter = 'host'
        if (data%cgroup >= 0 .and. data%cgroup <= bytes) then
            bytes = data%cgroup
            limiter = 'cgroup'
        end if
        if (recheck .and. data%high >= 0 .and. data%high <= bytes) then
            bytes = data%high
            limiter = 'high'
        end if
        ! This is a brake, not a second allocation round. Use the whole local
        ! domain even when the tightest ancestor covers only a subset.
        if (members <= 0) then
            bytes = unknown
        else if (bytes >= 0) then
            bytes = bytes/members
            if (address >= 0 .and. address <= bytes) then
                bytes = address
                limiter = 'address_space'
            end if
            bytes = bytes/2
        end if
        if (any([data%available,data%cgroup,address] == 0)) bytes = 0
        if (recheck .and. data%high == 0) bytes = 0
        if (bytes > 0) then
            if (address < 0 .and. address /= unlimited) bytes = unknown
            if (data%cgroup < 0 .and. data%cgroup /= unlimited .and. .not. unverified) bytes = unknown
            if (unverified .and. .not. recheck) then
                ! Only opted-in serial caches may use the bounded fallback.
                if (present(cache_workspace)) then
                    bytes = min(bytes,checked_add(cache_workspace, &
                        slurm_cache_share(data%quota,0_int64,cache_workspace,members)))
                    limiter = 'slurm_baseline'
                else if (data%legacy_groups) then
                    bytes = unknown
                end if
            end if
        end if
        if (bytes < 0) limiter = 'unknown_headroom'
        if (present(source)) source = limiter
    end function

end module memory_settings
