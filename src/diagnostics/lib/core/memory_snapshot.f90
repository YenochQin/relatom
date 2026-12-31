! The full runtime also captures process statistics and per-ancestor charges.
module memory_snapshot
    use iso_fortran_env, only: int64
    use memory_budget, only: unknown, unlimited, read_failed, invalid, remaining
    use memory_resources, only: resource_limits, group_identity, group_charge, group_walk, &
        read_process, read_identity, read_assignment, parse_size, slurm_quota, legacy_sort_headroom, &
        read_domain_limit, begin_groups, next_group, apply_level, end_groups, read_size, environment, &
        charge_keys, read_counters, apply_credit
    implicit none (type, external)
    private
    public :: group_identity, observation, group_depth, sample_memory, parse_size, slurm_quota
    public :: legacy_sort_headroom, group_headroom

    type, public, extends(group_charge) :: group_usage
        integer(int64) :: active = unknown, mapped = unknown, shmem = unknown, anon = unknown
    end type

    type, public, extends(resource_limits) :: snapshot
        integer(int64) :: ticks = unknown, total = unknown, rss = unknown, peak_rss = unknown, pss = unknown
        integer(int64) :: high_events = unknown, oom_events = unknown, rss_anon = unknown
        integer(int64) :: read_bytes = unknown, write_bytes = unknown
        character(16) :: quota_scope = 'unknown'
        type(group_usage), allocatable :: levels(:)
    end type
contains
    function observation(bytes) result(value)
        integer(int64), intent(in) :: bytes
        character(32) :: value
        select case (bytes)
        case (unknown)
            value = 'unknown'
        case (unlimited)
            value = 'unlimited'
        case (read_failed)
            value = 'read_failed'
        case (invalid)
            value = 'invalid'
        case default
            write(value,'(i0)') bytes
        end select
    end function

    pure integer function group_depth(member) result(depth)
        character(*), intent(in) :: member
        integer :: i
        depth = 0
        do i = 1,len(member)
            if (member(i:i) == '/') depth = depth+1
        end do
    end function

    subroutine working_usage(path,level)
        character(*), intent(in) :: path
        type(group_usage), intent(inout) :: level
        character(14), parameter :: keys(*) = [character(14) :: charge_keys,'active_file','file_mapped','shmem','anon']
        integer(int64) :: counters(size(keys))
        call read_counters(path,level%group_charge,keys,counters)
        call apply_credit(level%group_charge,counters)
        if (level%clean == unknown .or. level%clean == read_failed) return
        ! Optional observations overlap other counters and never enter the credit.
        if (counters(5) >= 0) level%active = counters(5)
        if (counters(6) >= 0) level%mapped = counters(6)
        if (counters(7) >= 0) level%shmem = counters(7)
        if (counters(8) >= 0) level%anon = counters(8)
    end subroutine

    subroutine sample_cgroup(prefix,data,detail)
        character(*), intent(in) :: prefix
        type(snapshot), intent(inout) :: data
        logical, optional, intent(in) :: detail
        type(group_walk) :: walk
        type(group_usage) :: level
        integer :: status
        character(:), allocatable :: path

        call begin_groups(prefix,data%resource_limits,walk)
        if (walk%done) return
        if (present(detail)) then
            if (detail) allocate(data%levels(0:group_depth(walk%suffix)),stat=status)
        end if
        path = walk%mount//walk%suffix
        data%high_events = read_size(path//'/memory.events','high ')
        data%oom_events = read_size(path//'/memory.events','oom ')
        do
            level = group_usage()
            if (.not. next_group(walk,.false.,level%group_charge,path)) exit
            if (level%hard >= 0 .or. level%high >= 0) call working_usage(path,level)
            if (allocated(data%levels)) data%levels(group_depth(walk%suffix)) = level
            call apply_level(walk,data%resource_limits,level%group_charge,.false.)
        end do
        call end_groups(walk,data%resource_limits,.false.)
    end subroutine

    ! Read one level on behalf of all ranks sharing that scope.
    integer(int64) function group_headroom(path,root_visible,details) result(bytes)
        character(*), intent(in) :: path
        logical, intent(in) :: root_visible
        type(group_usage), optional, intent(out) :: details
        type(group_usage) :: level
        call read_domain_limit(path,root_visible,level%group_charge)
        if (level%hard >= 0) call working_usage(path,level)
        bytes = remaining(level%hard,level%used)
        if (present(details)) details = level
    end function

    subroutine sample_memory(data,prefix,detail,identity)
        type(snapshot), intent(out) :: data
        character(*), optional, intent(in) :: prefix
        logical, optional, intent(in) :: detail
        type(group_identity), optional, intent(out) :: identity
        character(:), allocatable :: base,proc,file
        base = ''
        if (present(prefix)) base = prefix
        proc = base//'/proc'
        call system_clock(data%ticks)
        data%total = read_size(proc//'/meminfo','MemTotal:',.true.)
        call read_process(proc,data%resource_limits)
        file = proc//'/self/status'
        data%rss = read_size(file,'VmRSS:',.true.)
        data%peak_rss = read_size(file,'VmHWM:',.true.)
        if (present(detail)) then
            if (detail) then
                data%pss = read_size(proc//'/self/smaps_rollup','Pss:',.true.)
                data%rss_anon = read_size(file,'RssAnon:',.true.)
                data%read_bytes = read_size(proc//'/self/io','read_bytes:')
                data%write_bytes = read_size(proc//'/self/io','write_bytes:')
            end if
        end if
        if (present(identity)) then
            call read_identity(base,data%resource_limits,identity)
            if (present(detail)) then
                if (detail) call sample_cgroup(base,data,detail)
            end if
        else
            call sample_cgroup(base,data,detail)
        end if
        call read_assignment(data%resource_limits)
        if (data%scheduled) then
            data%quota_scope = 'job_unverified'
            if (environment('SLURM_STEP_ID') /= '') data%quota_scope = 'step_unverified'
        end if
    end subroutine
end module memory_snapshot
