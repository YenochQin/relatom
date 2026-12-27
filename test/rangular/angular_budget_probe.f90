! Synthetic sorted records only. Exercise the production writer without atomic kernels.
module budget_observations
    use iso_fortran_env, only: int64
    implicit none (type, external)
    integer :: samples = 0
contains
    integer(int64) function simulated_room(pressure,shared_ranks,prefix)
        logical, optional, intent(in) :: pressure
        integer, optional, intent(in) :: shared_ranks
        character(*), optional, intent(in) :: prefix
        if (present(prefix) .or. .not. present(shared_ranks)) error stop "missing domain"
        if (shared_ranks /= 48) error stop "incorrect domain size"
        if (.not. present(pressure)) error stop "missing pressure check"
        if (.not. pressure) error stop "pressure disabled"
        samples = samples+1
        simulated_room = huge(0_int64)
        if (samples == 3) simulated_room = 0
    end function
end module

program angular_budget_probe
    use iso_fortran_env, only: int64,real64
    use iso_c_binding, only: c_size_t
    use budget_observations, only: samples, simulated_room
    use angular_output, only: angular_writer,angular_parent
    use angular_lifetime, only: angular_boundary
    use rangular_profile, only: open_stage_profile,close_stage_profile
    use angular_merge_budget, only: merge_plan,measure_merge,plan_serial_merge
    use angular_runs, only: merge_bytes
    use angular_page_pool, only: page_pool
    use angular_group_sort, only: sort_angular_channel,check_sort_storage
    use angular_reader, only: angular_dataset
    use angular_sort_budget, only: sort_policy,sort_limits,auto_policy,channel_capacity,read_seal_mode,hybrid_seal
    use angular_columns, only: sparse_columns
    use coefficient_staging, only: coefficient_channel,initialize_channels,seal_channels
    use memory_budget, only: mib
    use grasp_parameters, only: orbital_index_radix
    implicit none (type, external)
    type(angular_writer), target :: output
    type(angular_dataset) :: published
    type(angular_parent) :: parent
    type(sparse_columns) :: structure
    type(coefficient_channel) :: channels(31:39)
    type(sort_limits) :: limits
    type(merge_plan) :: plan
    type(page_pool) :: pool
    logical :: pooled,hybrid
    type(sort_policy) :: policy
    integer :: i,key,channel,groups,scenario
    integer(int64) :: grant
    character(32) :: name

#ifdef CACHE_WRAP_MALLOC
    interface
        subroutine fail_allocation(initial,bytes) bind(c)
            import c_size_t
            integer(c_size_t), value :: initial,bytes
        end subroutine
    end interface
    integer, parameter :: scenarios = 4
#else
    integer, parameter :: scenarios = 3
#endif
    pooled = .false.
    hybrid = read_seal_mode(sort_policy(mode=auto_policy)) == hybrid_seal
    if (command_argument_count() == 1) then
        call get_command_argument(1,name)
        select case(name)
        case("lbl","pool-lbl")
            pooled = name == "pool-lbl"
            call prefix_case("prefix.spin-angular",2,.false.)
            call prefix_case("full.spin-angular",3,.false.)
            call prefix_case("reused.spin-angular",3,.true.)
            stop
        case("batch64","batch128","batch256")
            read(name(6:),*) i
            call stress_batch(i)
            stop
        case("room")
            plan = merge_plan(block=1,pending=20,io=30,minimum=50,target=200,workspace=90,refresh=.true.)
            call plan_serial_merge(plan,"room")
            print *,plan%workspace,trim(plan%source)
            stop
        case("profile","pool")
            pooled = name == "pool"
            call open_stage_profile("generation.rank000.csv")
        case default
            error stop "unknown scenario"
        end select
    end if
    do scenario = 1,scenarios
        write(name,'("case",i0,".spin-angular")') scenario
        call output%open(trim(name),0,1,77_int64,0,7,2,40,[2],0,repeat('a',64))
        call output%begin_block(1,2,1,0)
        policy = sort_policy(mode=auto_policy)
        grant = merge(64_int64,128_int64,scenario == 1)*mib
        if (pooled .and. scenario == 3) grant = mib
        if (pooled .and. scenario == 4) grant = 4*mib
        if (pooled) policy%cap = grant
        output%sort_capacity = channel_capacity(9,1,0,1,policy,limits,grant,'host')
        output%adaptive = .true.
        call initialize_channels(channels,output%staging_path,0,1,min(4096,output%sort_capacity), &
            output%sort_capacity,.true.,shared_ranks=48)
        if (pooled) call pool%start(channels,policy,limits,page_records=4096)
        channels(31)%sample_room => simulated_room
        samples = merge(0,10,scenario == 3)
        call structure%initialize(1,0,1,2,3,output%stream,output%next_position+4_int64)
        call structure%append(1,1,1)
        call structure%append(2,1,2)
        call structure%append(2,2,3)
        call structure%finish(3)
        call output%set_columns(structure%ends,structure%count)
        do i = 1,300000
#ifdef CACHE_WRAP_MALLOC
            if (scenario == 4 .and. i == 16385) &
                call fail_allocation(0_c_size_t,merge(49152_c_size_t,131072_c_size_t,pooled))
#endif
            key = 1+mod(i,16)
            key = key*orbital_index_radix+17+mod(i/16,20)
            if (pooled) then
                call pool%append(channels,31,2,2,key,real(i,real64))
            else
                call channels(31)%append(2,2,key,real(i,real64))
            end if
        end do
        if (pooled) then
            call pool%seal(channels,hybrid)
            call angular_boundary("sealed",output,parent,channels,structure)
            if (hybrid .and. scenario == 3 .and. channels(31)%runs%retained == 0) error stop "no hybrid channel"
            if (pool%peak > grant .or. pool%largest_batch > pool%batch_limit) error stop "pool charge"
            if ((scenario <= 2) .neqv. (channels(31)%batches == 0)) error stop "hot channel sharing"
            if (scenario == 4) then
                if (pool%allocation_failures /= 1) error stop "missing page failure"
                associate(frames=>channels(31)%runs%frames)
                    if (frames(1)%record_count /= 4096 .or. frames(2)%record_count <= 4096) error stop "width lock"
                end associate
            end if
        else
            call seal_channels(channels)
            select case(scenario)
            case(1)
                if (channels(31)%batches /= 2) error stop "64 MiB spill"
            case(2)
                if (channels(31)%batches /= 0) error stop "128 MiB resident"
            case(3)
                if (samples /= 3 .or. channels(31)%capacity /= 16384 .or. channels(31)%batches /= 19) &
                    error stop "pressure must freeze the first spilled frame width"
            case(4)
                if (channels(31)%capacity /= 16384 .or. channels(31)%batches /= 19) error stop "growth failure fallback"
            end select
            ! Keep the same disk width. Force a split in the middle of a group.
            if (scenario == 1) channels(31)%runs%window_capacity = 1021
        end if
        call measure_merge(output,parent,channels,policy,limits,plan)
        call plan_serial_merge(plan)
        if (pooled .and. plan%live /= pool%live) error stop "pool handoff"
        if (plan%live+plan%workspace > limits%applied) error stop "unexpected renewal"
        call check_sort_storage(output,parent,channels,plan)
#ifdef CACHE_WRAP_MALLOC
        if (scenario == 4 .and. .not. pooled) then
            channels(31)%runs%window_capacity = 1021
            plan%workspace = merge_bytes(2,1021)
            ! Fail after the three integer arrays of the first input window.
            call fail_allocation(0_c_size_t,8168_c_size_t)
        end if
#endif
        do channel = 31,39
            call sort_angular_channel(output,parent,channels(channel),groups,plan)
            if (channel == 31 .and. groups /= 320) error stop "directory growth"
        end do
        if (scenario == 3 .and. .not. pooled) then
            if (channels(31)%runs%passes /= 0 .or. channels(31)%runs%final_inputs /= 19) error stop "19-way direct"
        end if
        if (.not. pooled .and. scenario == 4 .and. channels(31)%runs%window_capacity /= 510) error stop "window allocation retry"
        call output%end_block()
        if (pooled) call angular_boundary("block_done",output,parent,channels,structure)
        call output%prepare_completion()
        call output%finish()
        call output%publish()
        call published%open(output%path,0,1,1)
        call published%select_block(1)
        if (published%current%contribution_count /= 300000) error stop "bad block"
        call output%verify_publication(published)
    end do
    call close_stage_profile()
contains
    ! Optional large synthetic check, outside the small default CTest suite.
    subroutine stress_batch(batch_mib)
        integer, intent(in) :: batch_mib
        type(coefficient_channel) :: data(31:42)
        type(page_pool) :: pages
        integer, parameter :: records = 14000000
        integer :: j,k,offset,used
        integer, allocatable :: cols(:),positions(:),labels(:)
        real(real64), allocatable :: values(:)

        call initialize_channels(data,"stress",0,1,4096,adaptive=.true.,shared_ranks=48)
        call pages%start(data,sort_policy(mode=auto_policy),sort_limits(applied=1536*mib,source="host"),4096,batch_mib)
        data(42)%sample_room => simulated_room
        samples = 0
        do j = 1,records
            call pages%append(data,42,j,1+(j-1)/17,1+mod(j,4),real(j,real64))
        end do
        call pages%seal(data)
        if (pages%pressure_stops /= 1 .or. pages%peak > pages%budget) error stop "stress budget"
        associate(r=>data(42)%runs)
            if (r%frames(1)%record_count /= 4096 .or. r%frames(2)%record_count /= pages%batch_limit) &
                error stop "first spill locked V(10)"
            print *, "cap_MiB",batch_mib,"frames",r%frame_count,"bytes",r%stream_bytes()
            call data(42)%merge_runs(1,42,128*mib)
            call r%take_output(cols,positions,labels,values)
            used = 0
            offset = 0
            do k = 1,4
                do j = 1,records
                    if (1+mod(j,4) /= k) cycle
                    if (offset == used) then
                        call r%next(cols,positions,labels,values,used)
                        offset = 0
                    end if
                    offset = offset+1
                    if (cols(offset) /= j .or. positions(offset) /= 1+(j-1)/17 .or. labels(offset) /= k .or. &
                        transfer(values(offset),0_int64) /= transfer(real(j,real64),0_int64)) error stop "stress order"
                end do
            end do
            if (r%offset /= records .or. offset /= used .or. r%passes /= 0) error stop "stress length"
        end associate
        print *, "stress verified"
    end subroutine

    ! The parent's shared group must be consumed once across child windows.
    subroutine prefix_case(path,csfs,reuse)
        character(*), intent(in) :: path
        integer, intent(in) :: csfs
        logical, intent(in) :: reuse
        type(angular_parent) :: prefix
        type(coefficient_channel) :: data(31:33)
        type(sparse_columns) :: sparse
        type(angular_writer), target :: writer
        type(angular_dataset) :: reader
        integer :: j,distinct
        integer, parameter :: shared = 3*orbital_index_radix+17

        if (reuse) then
            call prefix%dataset%open("prefix.spin-angular",0,1,1)
            call prefix%dataset%select_block(1)
            prefix%block = 1
            prefix%orbitals = [(j,j=1,40)]
        end if
        call writer%open(path,0,1,77_int64,0,1,2,40,[csfs],0,repeat('a',64))
        call writer%begin_block(1,csfs,1,0)
        call sparse%initialize(1,0,1,csfs,5,writer%stream,writer%next_position+4_int64)
        call sparse%append(1,1,1)
        call sparse%append(2,1,2)
        call sparse%append(2,2,3)
        if (csfs == 3) then
            call sparse%append(3,1,4)
            call sparse%append(3,3,5)
        end if
        call sparse%finish(merge(5,3,csfs == 3))
        call writer%set_columns(sparse%ends,sparse%count)
        call initialize_channels(data,writer%staging_path,0,1,merge(11,128,reuse))
        limits = sort_limits(applied=64*mib,source="host")
        policy = sort_policy(mode=auto_policy)
        if (reuse .and. pooled) then
            limits%applied = 8192
            policy%cap = limits%applied
            call pool%start(data,policy,limits,page_records=1)
        end if
        if (.not. reuse) then
            call data(31)%append(2,2,2*orbital_index_radix+17,-1.0_real64)
            call data(31)%append(2,2,shared,-2.0_real64)
        end if
        if (csfs == 3) then
            do j = 1,53
                key = merge(orbital_index_radix+17,shared,mod(j,7) == 0)
                if (reuse .and. pooled) then
                    call pool%append(data,31,3,4,key,real(j,real64))
                else
                    call data(31)%append(3,4,key,real(j,real64))
                end if
            end do
        end if
        if (reuse .and. pooled) then
            call pool%seal(data,hybrid)
            if (data(31)%batches < 2) error stop "paged LBL fixture must spill"
            if (hybrid) then
                if (data(31)%runs%retained <= 0) error stop "LBL tail was drained"
                data(31)%runs%window_capacity = 3
            end if
        else
            call seal_channels(data)
        end if
        if (reuse .and. .not. pooled) then
            if (data(31)%batches /= 5) error stop "LBL fixture must spill"
            data(31)%runs%window_capacity = 3
        end if
        call measure_merge(writer,prefix,data,policy,limits,plan)
        if (reuse .and. plan%io < 24*2) error stop "parent decode not charged"
        if (reuse .and. .not. pooled .and. plan%workspace /= merge_bytes(5,3)) error stop "LBL merge accounting"
        call plan_serial_merge(plan)
        do j = 31,33
            call sort_angular_channel(writer,prefix,data(j),distinct,plan)
            if (j == 31 .and. distinct /= csfs) error stop "LBL group count"
        end do
        if (reuse .and. .not. pooled .and. data(31)%runs%final_inputs /= 5) error stop "LBL direct"
        call writer%end_block()
        call writer%prepare_completion()
        call writer%finish()
        call writer%publish()
        call reader%open(path,0,1,1)
        call reader%select_block(1)
        if (reader%current%contribution_count /= merge(55,2,csfs == 3)) error stop "LBL contribution count"
        call writer%verify_publication(reader)
        if (reuse) call prefix%dataset%close()
    end subroutine
end program
