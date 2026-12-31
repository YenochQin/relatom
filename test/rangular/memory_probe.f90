program memory_probe
    use application_config, only: install_config
    use iso_c_binding, only: nul => c_null_char
    use iso_fortran_env, only: int64
    use memory_ledger, only: memory_object
    use memory_budget
    use memory_snapshot
    use memory_settings, only: observed_room, growth_room
    use angular_sort_budget, only: plan_channel_budget, sort_limits, read_sort_policy, sort_policy, &
        capacity_for_bytes, auto_policy
    implicit none (type, external)
    integer(int64), parameter :: maximum = huge(0_int64), gib = 1024*mib
    type(memory_decision) :: result
    type(budget_comparison) :: comparison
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
    result = scope_budget(300*gib,0_int64,200*gib)
    comparison = compare_budget(300*gib,0_int64,200*gib,unknown,.false.)
    if (result%deficit /= 50*gib .or. result%source /= 'reserve_shortfall') error stop 17
    if (comparison%minimum_gap /= 0 .or. comparison%margin /= 100*gib .or. &
        comparison%gap /= unknown .or. comparison%status /= 'uncalibrated') error stop 18
    comparison = compare_budget(21_int64,2_int64,9_int64,10_int64,.false.)
    if (comparison%gap /= 0 .or. comparison%status /= 'within_model') error stop 19
    comparison = compare_budget(21_int64,2_int64,9_int64,11_int64,.false.)
    if (comparison%gap /= 1 .or. comparison%status /= 'uncertainty_shortfall') error stop 20
    comparison = compare_budget(0_int64,1_int64,0_int64,unknown,.true.)
    if (comparison%minimum_gap /= 1 .or. comparison%status /= 'hard_shortfall') error stop 21
    comparison = compare_budget(0_int64,0_int64,1_int64,0_int64,.false.)
    if (comparison%gap /= 1 .or. comparison%status /= 'estimate_shortfall') error stop 22
    comparison = compare_budget(maximum,maximum,1_int64,unknown,.false.)
    if (comparison%status /= 'invalid_requirements' .or. comparison%minimum_gap /= unknown) error stop 23
    comparison = compare_budget(maximum,0_int64,maximum,1_int64,.false.)
    if (comparison%status /= 'invalid_requirements' .or. comparison%gap /= unknown) error stop 24
    comparison = compare_budget(unlimited,0_int64,1_int64,unknown,.true.)
    if (comparison%status /= 'unlimited' .or. comparison%gap /= unknown) error stop 25
    comparison = compare_budget(read_failed,0_int64,1_int64,unknown,.true.)
    if (comparison%status /= 'unobserved' .or. comparison%margin /= unknown) error stop 26
    call install_config("spin-angular","window_power"//nul//"1"//nul)
    call get_command_argument(1,prefix)
    if (prefix == 'ledger') then
        block
            type(memory_object) :: old,grown,failed
            integer(int64), allocatable :: values(:),larger(:)
            integer :: status,i
            do i=1,3
                call old%request('fixture',0,i,64_int64)
                allocate(values(4),stat=status)
                call old%acquire(status,8*size(values,kind=int64),32_int64)
                values(:2)=0
                call old%touch(16_int64)
                call old%touch(16_int64)
                call failed%request('fixture',0,i,128_int64,replacing=old)
                call failed%acquire(1)
                call grown%request('fixture',0,i,80_int64,replacing=old)
                allocate(larger(10),stat=status)
                call grown%acquire(status,promised=16_int64)
                larger(:2)=values(:2)
                call grown%touch(16_int64)
                call move_alloc(larger,values)
                call grown%move_to(old)
                deallocate(values)
                call old%release()
            end do
        end block
        stop
    end if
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
        call plan_channel_budget(9,1,0,1,policy,limits)
        serial = capacity_for_bytes(9,limits%applied)
        call plan_channel_budget(9,1,0,1,policy,limits,128*mib,source='host')
        parallel = capacity_for_bytes(9,limits%applied)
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
