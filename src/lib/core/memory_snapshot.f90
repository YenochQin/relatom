! Linux observations. An optional filesystem prefix allows isolated procfs fixtures.
module memory_snapshot
    use iso_fortran_env, only: int64, iostat_end, iostat_eor
    use memory_budget, only: unknown, unlimited, read_failed, invalid, mib, checked_product, checked_add, remaining
    implicit none (type, external)
    private
    public :: sample_memory, parse_size, slurm_quota, legacy_sort_headroom, observation

    public :: group_headroom, group_depth
    ! Internal membership is exchanged only inside a shared domain, never logged.
    type, public :: group_identity
        character(4096) :: mount = '', member = '', hierarchy = ''
        logical :: root_visible = .false.
    end type

    ! Keep the inputs of a single decision together. No cgroup paths in reports.
    type, public :: group_usage
        integer(int64) :: hard = unknown, high = unknown, current = unknown, used = unknown
        integer(int64) :: file = unknown, inactive = unknown, dirty = unknown, writeback = unknown
        integer(int64) :: clean = unknown, active = unknown, mapped = unknown, shmem = unknown, anon = unknown
    end type

    type, public :: snapshot
        integer(int64) :: ticks = unknown, total = unknown, available = unknown
        integer(int64) :: address_limit = unknown, virtual_size = unknown, rss = unknown, peak_rss = unknown, pss = unknown
        integer(int64) :: cgroup = unknown, high = unknown, high_events = unknown, oom_events = unknown
        integer(int64) :: rss_anon = unknown, read_bytes = unknown, write_bytes = unknown
        integer(int64) :: quota = unknown
        logical :: scheduled = .false., legacy_groups = .false.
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

    pure integer(int64) function parse_size(input,kib) result(bytes)
        character(*), intent(in) :: input
        logical, optional, intent(in) :: kib
        character(:), allocatable :: token
        integer :: i
        logical :: scaled
        scaled = .false.
        if (present(kib)) scaled = kib
        bytes = invalid
        token = trim(adjustl(input))
        do i = 1,len(token)
            if (token(i:i) == achar(9)) token(i:i) = " "
        end do
        token = trim(adjustl(token))
        if (scaled) then
            i = len(token)
            if (i < 4) return
            if (token(i-2:) /= ' kB') return
            token = trim(token(:i-3))
        end if
        if (len(token) == 0 .or. verify(token,'0123456789') /= 0) return
        bytes = 0
        do i = 1,len(token)
            bytes = checked_add(checked_product(bytes,10_int64),int(iachar(token(i:i))-iachar('0'),int64))
            if (bytes < 0) return
        end do
        if (scaled) bytes = checked_product(bytes,1024_int64)
    end function

    pure integer(int64) function slurm_quota(node,cpu,cpus) result(bytes)
        character(*), intent(in) :: node,cpu,cpus
        bytes = unknown
        if (node /= '' .and. cpu /= '') then
            bytes = invalid
        else if (node /= '') then
            bytes = checked_product(parse_size(node),mib)
        else if (cpu /= '') then
            if (cpus == '') return
            bytes = checked_product(checked_product(parse_size(cpu),mib),parse_size(cpus))
        end if
        ! A zero request can mean all memory on the node.
        if (bytes == 0) bytes = unknown
    end function

    function environment(name) result(value)
        character(*), intent(in) :: name
        character(64) :: value
        integer :: status
        call get_environment_variable(name,value,status=status)
        if (status == 1) value = ''
        if (status /= 0 .and. status /= 1) value = '?'
        if (status == 0 .and. value == '') value = '?'
    end function

    ! Reject truncated records. Missing keys and failed reads are distinct.
    function field(file,key,state) result(value)
        character(*), intent(in) :: file,key
        integer(int64), intent(out) :: state
        character(:), allocatable :: value
        character(8192) :: line
        integer :: unit,status
        value = ''
        state = read_failed
        open(newunit=unit,file=file,status='old',action='read',iostat=status)
        if (status /= 0) return
        do
            read(unit,'(a)',advance='no',iostat=status) line
            if (status == iostat_end) state = unknown
            if (status == 0) state = invalid
            if (status /= iostat_eor) exit
            if (line(:len(key)) /= key) cycle
            value = trim(adjustl(line(len(key)+1:)))
            state = 0
            if (value == '') state = invalid
            exit
        end do
        close(unit)
    end function

    integer(int64) function read_size(file,key,kib,allow_max) result(bytes)
        character(*), intent(in) :: file,key
        logical, optional, intent(in) :: kib,allow_max
        character(:), allocatable :: value
        value = field(file,key,bytes)
        if (bytes /= 0) return
        bytes = parse_size(value,kib)
        if (present(allow_max)) then
            if (allow_max .and. value == 'max') bytes = unlimited
        end if
    end function

    pure function word(line,number) result(token)
        character(*), intent(in) :: line
        integer, intent(in) :: number
        character(:), allocatable :: token
        integer :: i,start,finish
        start = 1
        do i = 1,number
            do while (start <= len(line))
                if (line(start:start) /= ' ') exit
                start = start+1
            end do
            finish = index(line(start:),' ')+start-1
            if (finish == start-1) finish = len(line)+1
            token = line(start:finish-1)
            if (finish > len(line)) then
                if (i /= number) token = ''
                return
            end if
            start = finish+1
        end do
    end function

    pure logical function safe_path(path)
        character(*), intent(in) :: path
        safe_path = index(path,'/') == 1 .and. index(path//'/','/../') == 0 .and. &
            index(path//'/','/./') == 0 .and. index(path,'//') == 0 .and. index(path,achar(92)) == 0
    end function

    subroutine locate_cgroup(proc,mount,suffix,state,root_visible,legacy_groups,hierarchy)
        character(*), intent(in) :: proc
        character(:), allocatable, intent(out) :: mount,suffix
        integer(int64), intent(out) :: state
        logical, intent(out) :: root_visible,legacy_groups
        character(:), allocatable, optional, intent(out) :: hierarchy
        character(:), allocatable :: member,root,point
        character(8192) :: line
        integer :: unit,status,best,used,separator,path_start
        root_visible = .false.
        legacy_groups = .false.
        member = field(proc//'/self/cgroup','0::',state)
        if (state == unknown) then
            ! A readable v1 membership is distinct from a failed v2 lookup.
            member = field(proc//'/self/cgroup','',state)
            separator = index(member,':')
            if (state == 0 .and. separator > 1) then
                path_start = index(member(separator+1:),':/')
                if (path_start > 1) legacy_groups = parse_size(member(:separator-1)) > 0 .and. &
                    safe_path(member(separator+path_start+1:))
            end if
            state = unknown
        end if
        if (state /= 0) return
        state = invalid
        if (.not. safe_path(member)) return
        state = read_failed
        open(newunit=unit,file=proc//'/self/mountinfo',action='read',status='old',iostat=status)
        if (status /= 0) return
        best = huge(0)
        state = unknown
        do
            ! Search only the bytes read, without scanning the blank-padded buffer.
            read(unit,'(a)',advance='no',size=used,iostat=status) line
            if (status == iostat_eor) then
                status = 0
            else if (status == 0) then
                ! Preserve the advancing read's truncation of long mount records.
                read(unit,'(a)',iostat=status)
            end if
            if (status == iostat_end) exit
            if (status /= 0) then
                state = read_failed
                exit
            end if
            if (index(line(:used),' - cgroup2 ') == 0) cycle
            root = word(line,4)
            point = word(line,5)
            if (.not. safe_path(root) .or. .not. safe_path(point)) cycle
            if (root == '/') root = ''
            if (index(member// '/',root//'/') /= 1 .or. len(root) >= best) cycle
            ! Prefer the widest visible hierarchy, counting each ancestor once.
            best = len(root)
            root_visible = best == 0
            mount = point
            if (present(hierarchy)) hierarchy = word(line,3)//":"//root
            suffix = member(len(root)+1:)
            if (suffix == '/') suffix = ''
            state = 0
        end do
        close(unit)
    end subroutine

    pure integer function group_depth(member) result(depth)
        character(*), intent(in) :: member
        integer :: i
        depth = 0
        do i = 1,len(member)
            if (member(i:i) == '/') depth = depth+1
        end do
    end function

    subroutine sample_cgroup(prefix,data,detail)
        character(*), intent(in) :: prefix
        type(snapshot), intent(inout) :: data
        logical, optional, intent(in) :: detail
        character(:), allocatable :: mount,suffix
        logical :: root_visible
        integer :: status
        call locate_cgroup(prefix//'/proc',mount,suffix,data%cgroup,root_visible,data%legacy_groups)
        if (data%cgroup /= 0) return
        if (present(detail)) then
            ! The aggregate decision remains available even if optional diagnostics cannot fit.
            if (detail) allocate(data%levels(0:group_depth(suffix)),stat=status)
        end if
        call walk_limits(prefix//mount,suffix,root_visible,data,.false.)
    end subroutine

    ! Estimate working usage at this level only. The counters overlap, so
    ! conservatively charge all dirty and writeback pages against inactive file
    ! pages. Missing or inconsistent statistics leave the full charge intact.
    subroutine working_usage(path,level)
        character(*), intent(in) :: path
        type(group_usage), intent(inout) :: level
        character(256) :: line
        character(14), parameter :: keys(*) = [character(14) :: 'file','inactive_file','file_dirty', &
            'file_writeback','active_file','file_mapped','shmem','anon']
        integer(int64) :: counters(size(keys))
        integer :: unit,status,i,split

        level%used = level%current
        if (level%current <= 0) return
        level%clean = read_failed
        open(newunit=unit,file=path//'/memory.stat',status='old',action='read',iostat=status)
        if (status /= 0) return
        counters = unknown
        do
            read(unit,'(a)',advance='no',iostat=status) line
            if (status /= iostat_eor) exit
            split = scan(line,' '//achar(9))
            if (split <= 1) cycle
            do i = 1,size(keys)
                if (line(:split-1) /= keys(i)) cycle
                counters(i) = parse_size(line(split+1:))
                exit
            end do
        end do
        close(unit)
        level%file = counters(1)
        level%inactive = counters(2)
        level%dirty = counters(3)
        level%writeback = counters(4)
        if (status /= iostat_end) return
        level%clean = invalid
        ! Optional observations overlap other counters and never enter the credit.
        if (counters(5) >= 0) level%active = counters(5)
        if (counters(6) >= 0) level%mapped = counters(6)
        if (counters(7) >= 0) level%shmem = counters(7)
        if (counters(8) >= 0) level%anon = counters(8)
        if (any(counters(:4) < 0) .or. level%file > level%current .or. level%inactive > level%file) return
        level%clean = remaining(remaining(level%inactive,level%dirty),level%writeback)
        level%used = level%current-level%clean
    end subroutine

    subroutine walk_limits(mount,member,root_visible,data,legacy)
        character(*), intent(in) :: mount,member
        logical, intent(in) :: root_visible,legacy
        type(snapshot), intent(inout) :: data
        character(:), allocatable :: suffix,path
        integer(int64) :: free,issue,high
        type(group_usage) :: level
        logical :: exists
        data%cgroup = unlimited
        issue = 0
        suffix = member
        path = mount//suffix
        if (.not. legacy) then
            data%high_events = read_size(path//'/memory.events','high ')
            data%oom_events = read_size(path//'/memory.events','oom ')
        end if
        do
            path = mount//suffix
            if (suffix == '' .and. root_visible) then
                inquire(file=path//'/memory.max',exist=exists)
                if (.not. exists) then
                    inquire(file=path//'/cgroup.controllers',exist=exists)
                    if (.not. exists .and. .not. legacy) issue = read_failed
                    exit
                end if
            end if
            level = group_usage()
            level%hard = read_size(path//'/memory.max','',allow_max=.true.)
            if (.not. legacy) level%high = read_size(path//'/memory.high','',allow_max=.true.)
            if (level%hard >= 0 .or. .not. legacy) level%current = read_size(path//'/memory.current','')
            level%used = level%current
            if (.not. legacy .and. (level%hard >= 0 .or. level%high >= 0)) call working_usage(path,level)
            if (allocated(data%levels)) data%levels(group_depth(suffix)) = level
            free = remaining(level%hard,level%used)
            if (free >= 0) then
                if (data%cgroup < 0 .or. free < data%cgroup) data%cgroup = free
            else if (free /= unlimited) then
                issue = free
            end if
            if (.not. legacy) then
                high = remaining(level%high,level%used)
                if (high >= 0) then
                    if (data%high < 0 .or. high < data%high) data%high = high
                else if (data%high == unknown) then
                    data%high = high
                end if
            end if
            if (suffix == '') exit
            suffix = suffix(:scan(suffix,'/',back=.true.)-1)
        end do
        if (issue < 0 .and. (legacy .or. data%cgroup /= 0)) data%cgroup = issue
    end subroutine

    ! Read one level on behalf of all ranks sharing that scope.
    integer(int64) function group_headroom(path,root_visible,details) result(bytes)
        character(*), intent(in) :: path
        logical, intent(in) :: root_visible
        type(group_usage), optional, intent(out) :: details
        type(group_usage) :: level
        logical :: exists
        bytes = read_failed
        if (root_visible) then
            inquire(file=path//'/memory.max',exist=exists)
            if (.not. exists) then
                inquire(file=path//'/cgroup.controllers',exist=exists)
                if (exists) bytes = unlimited
                return
            end if
        end if
        level%hard = read_size(path//'/memory.max','',allow_max=.true.)
        bytes = level%hard
        if (level%hard >= 0) then
            level%current = read_size(path//'/memory.current','')
            call working_usage(path,level)
            bytes = remaining(level%hard,level%used)
        end if
        if (present(details)) details = level
    end function

    subroutine sample_memory(data,prefix,detail,identity)
        type(snapshot), intent(out) :: data
        character(*), optional, intent(in) :: prefix
        logical, optional, intent(in) :: detail
        type(group_identity), optional, intent(out) :: identity
        character(:), allocatable :: base,proc,file,line,mount,suffix,hierarchy
        integer(int64) :: state
        character(64) :: node,cpu,cpus
        base = ''
        if (present(prefix)) base = prefix
        proc = base//'/proc'
        call system_clock(data%ticks)
        data%total = read_size(proc//'/meminfo','MemTotal:',.true.)
        data%available = read_size(proc//'/meminfo','MemAvailable:',.true.)
        file = proc//'/self/status'
        data%virtual_size = read_size(file,'VmSize:',.true.)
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
        line = field(proc//'/self/limits','Max address space ',data%address_limit)
        if (data%address_limit == 0) then
            data%address_limit = parse_size(word(line,1))
            if (word(line,1) == 'unlimited') data%address_limit = unlimited
            if (word(line,3) /= 'bytes') data%address_limit = invalid
        end if
        if (present(identity)) then
            call locate_cgroup(proc,mount,suffix,state,identity%root_visible,data%legacy_groups,hierarchy)
            if (state == 0) then
                if (len(base//mount) <= len(identity%mount) .and. len(suffix) <= len(identity%member) .and. &
                    len(hierarchy) <= len(identity%hierarchy)) then
                    identity%hierarchy = hierarchy
                    identity%mount = base//mount
                    identity%member = suffix
                end if
            end if
            if (present(detail)) then
                if (detail) call sample_cgroup(base,data,detail)
            end if
        else
            call sample_cgroup(base,data,detail)
        end if
        node = environment('SLURM_MEM_PER_NODE')
        cpu = environment('SLURM_MEM_PER_CPU')
        cpus = environment('SLURM_CPUS_ON_NODE')
        data%scheduled = environment('SLURM_JOB_ID') /= '' .or. node /= '' .or. cpu /= ''
        if (data%scheduled) then
            data%quota_scope = 'job_unverified'
            if (environment('SLURM_STEP_ID') /= '') data%quota_scope = 'step_unverified'
            data%quota = slurm_quota(node,cpu,cpus)
        end if
    end subroutine

    ! Keep the original G/H mount assumption and unknown-data fallback for
    ! applied capacity. Only the advisory path resolves mountinfo during I1.
    integer(int64) function legacy_sort_headroom() result(available)
        type(snapshot) :: data
        character(:), allocatable :: member
        integer(int64) :: state
        available = unknown
        data%available = read_size('/proc/meminfo','MemAvailable:',.true.)
        if (data%available < 0) return
        member = field('/proc/self/cgroup','0::',state)
        if (state /= 0 .or. .not. safe_path(member)) return
        if (member == '/') member = ''
        call walk_limits('/sys/fs/cgroup',member,.true.,data,.true.)
        if (data%cgroup == unlimited) available = data%available
        if (data%cgroup >= 0) available = min(data%available,data%cgroup)
    end function
end module memory_snapshot
