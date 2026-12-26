program memory_probe
    use iso_fortran_env, only: int64
    use memory_budget
    use memory_snapshot
    use memory_settings, only: observed_room, growth_room
    use angular_sort_budget, only: channel_capacity, sort_limits, read_sort_policy, sort_policy, &
        capacity_for_bytes, auto_policy
    implicit none (type, external)
    integer(int64), parameter :: maximum = huge(0_int64), gib = 1024*mib
    type(memory_decision) :: result
    type(snapshot) :: data
    type(sort_limits) :: limits
    type(sort_policy) :: policy
    character(4096) :: prefix
    integer :: serial,parallel

    if (checked_add(maximum,1_int64) /= invalid .or. checked_add(maximum,0_int64) /= maximum) error stop 1
    if (checked_product(maximum,2_int64) /= invalid .or. checked_product(maximum,0_int64) /= 0) error stop 2
    if (aligned_size(maximum,8_int64) /= invalid .or. aligned_size(9_int64,8_int64) /= 16) error stop 3
    if (remaining(1_int64,2_int64) /= 0 .or. remaining(2_int64,read_failed) /= read_failed) error stop 4
    if (fits_count(2147483648_int64,2147483647_int64) .or. .not. fits_count(maximum,maximum)) error stop 5
    if (parse_size('9223372036854775808') /= invalid .or. parse_size('9007199254740992 kB',.true.) /= invalid) error stop 6
    if (parse_size('1 MB',.true.) /= invalid .or. parse_size('-1') /= invalid .or. parse_size('') /= invalid) error stop 7
    if (slurm_quota('64','','') /= 64*mib .or. slurm_quota('','8','4') /= 32*mib) error stop 8
    if (slurm_quota('1','1','4') /= invalid .or. slurm_quota('','8','') /= unknown) error stop 9
    result = scope_budget(24*gib,0_int64,4*gib)
    if (result%elastic/4 /= 2*gib .or. result%reserve /= 12*gib) error stop 10
    result = scope_budget(20_int64,2_int64,8_int64)
    if (result%elastic /= 0 .or. result%deficit /= 0) error stop 11
    result = scope_budget(20_int64,2_int64,9_int64)
    if (result%deficit /= 1 .or. result%source /= 'reserve_shortfall') error stop 12
    result = scope_budget(7_int64,2_int64,9_int64)
    if (result%source /= 'mandatory_shortfall') error stop 13
    call get_command_argument(1,prefix)
    if (command_argument_count() == 2) then
        block
            integer(int64) :: observed,growth,serial
            character(24) :: limiter
            observed = observed_room(pressure=.true.,prefix=trim(prefix),shared_ranks=48,source=limiter)
            growth = growth_room(pressure=.true.,prefix=trim(prefix),shared_ranks=48)
            serial = observed_room(prefix=trim(prefix),cache_workspace=0_int64)
            write(*,'(3(i0,1x),a)') observed,growth,serial,trim(limiter)
        end block
    else if (prefix == '') then
        policy = read_sort_policy()
        serial = channel_capacity(9,1,0,1,policy,limits)
        parallel = channel_capacity(9,1,0,1,policy,limits,128*mib,'host')
        if (capacity_for_bytes(9,279_int64) /= 0 .or. capacity_for_bytes(9,280_int64) /= 1) error stop 15
        if (policy%mode == auto_policy .and. policy%cap == unlimited .and. parallel /= 479349) error stop 16
        if (limits%applied/280 < parallel) error stop 14
        write(*,'(i0,1x,i0)') serial,parallel
    else
        call sample_memory(data,trim(prefix),.true.)
        write(*,'(*(i0,1x))') data%available,data%cgroup,data%address_limit,data%virtual_size,data%rss, &
            data%peak_rss,data%pss,data%high,data%high_events,data%oom_events,data%quota, &
            observed_room(pressure=.true.,prefix=trim(prefix))
    end if
end program
