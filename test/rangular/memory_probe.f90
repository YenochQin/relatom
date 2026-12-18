program memory_probe
    use iso_fortran_env, only: int64
    use memory_budget
    use memory_snapshot
    use angular_sort_budget, only: channel_capacity
    implicit none (type, external)
    integer(int64), parameter :: maximum = huge(0_int64), gib = 1024*mib
    type(memory_decision) :: result
    type(snapshot) :: data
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
    result = sort_advice(48*gib,24*gib,gib,4,unlimited)
    if (result%elastic /= 512*mib .or. result%source /= 'address_space') error stop 14
    result = sort_advice(48*gib,24*gib,unlimited,4,unlimited)
    if (result%elastic /= 3*gib .or. result%source /= 'cgroup') error stop 15
    result = sort_advice(unknown,0_int64,read_failed,4,unlimited)
    if (result%elastic /= 0) error stop 16
    result = sort_advice(48*gib,unknown,unlimited,4,mib)
    if (result%elastic /= unknown) error stop 17
    result = sort_advice(48*gib,unlimited,unlimited,1,mib)
    if (result%elastic /= mib .or. result%source /= 'rank_limit') error stop 18
    result = sort_advice(48*gib,unlimited,unlimited,4,unlimited,.true.)
    if (result%elastic /= unknown .or. result%source /= "unverified_quota") error stop 19

    call get_command_argument(1,prefix)
    if (prefix == '') then
        serial = channel_capacity(9,1,0,1,.false.)
        parallel = channel_capacity(9,1,0,1,.true.)
        write(*,'(i0,1x,i0)') serial,parallel
    else
        call sample_memory(data,trim(prefix),.true.)
        write(*,'(*(i0,1x))') data%available,data%cgroup,data%address_limit,data%virtual_size,data%rss, &
            data%peak_rss,data%pss,data%high,data%high_events,data%oom_events,data%quota
    end if
end program
