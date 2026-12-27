program mpi_memory_budget_probe
    use iso_fortran_env, only: int64
    use mpi_f08
    use mpi_runtime, only: initialize_mpi_runtime
    use angular_sort_budget_mpi, only: plan_sort_budget
    use angular_sort_budget, only: sort_policy,auto_policy,read_sort_policy
    use solver_memory, only: solver_requirements
    use mpi_solver_memory, only: check_mpi_solver
    use mpi_memory_budget
    use mpi_shared_csf_descriptors, only: allocate_shared_csf, release_shared_csf, resident_csf_bytes
    use memory_budget, only: unlimited, unknown, mib
    use memory_settings, only: slurm_baseline
    use memory_snapshot, only: snapshot, group_identity, sample_memory
    implicit none (type, external)
    type(mpi_comm) :: domain,partition
    type(sort_policy) :: sorting
    type(memory_request) :: request
    type(memory_grant) :: result
    type(snapshot) :: data
    type(group_identity) :: identity
    integer :: capacity,rank,n,status,mode,processor_length,local_size
    integer(int64) :: expected
    character(mpi_max_processor_name) :: processor

    call initialize_mpi_runtime(rank,n,processor,processor_length)
    if (command_argument_count() == 1) then
        block
            character(4096) :: prefix
            call get_command_argument(1,prefix)
            call check_mpi_solver(solver_requirements(stage='fixture',assembly=merge(50_int64,100_int64,rank==0)), &
                7,trim(prefix))
            print *, 'reached allocation boundary'
            call mpi_finalize(status)
            stop
        end block
    end if
    sorting = read_sort_policy()
    call require(sorting%mode == auto_policy,'default MPI sorting policy')
    sorting%cap = 1048576_int64
    call open_memory_domain(domain,mode,sorting%mode,sorting%cap)
    call require(mode == merge(0,2,n == 2),'report mode')
    call mpi_comm_size(domain,local_size)
    call require(local_size == n,'fixture requires one physical node')

    ! Exercise the production sampler and an actual shared window across release.
    call allocate_shared_csf(1)
    call require(resident_csf_bytes() > 0,'resident descriptor size')
    call sample_memory(data,detail=.true.,identity=identity)
    call coordinate_memory(domain,data,identity,request,result)
    call require(result%members == n .and. result%owner == 0,'shared owner')
    call plan_sort_budget(domain,mode,sorting,1,9,rank,n,1,n,capacity)
    call require(capacity >= 1 .and. capacity <= 3744,'automatic cap')
    if (rank > 0) call require(capacity == 1,'empty rank minimum')
    sorting%cap = unlimited
    call plan_sort_budget(domain,mode,sorting,1,9,rank,n,n,n,capacity,'slurm')
    call require(capacity == 239674,'unverified job keeps 64 MiB including minimum')
    sorting%cap = 2*mib
    call plan_sort_budget(domain,mode,sorting,1,9,rank,n,n,n,capacity,'slurm')
    call require(capacity == 7489,'explicit cap lowers baseline')
    call check_contractions()
    call release_shared_csf()
    call require(resident_csf_bytes() == 0,'released descriptor')
    call check_merge()
    call check_paged_merge(.false.)
    call check_paged_merge(.true.)
    data = snapshot(available=2000,address_limit=unlimited)
    identity = group_identity(mount='fixture',member='/job')
    request = memory_request(mandatory=10,pending=2,demand=1000,shared=40,shared_pending=4)
    if (rank == 0) request%mandatory = 50
    call coordinate_memory(domain,data,identity,request,result)
    expected = (800-44-40-12*n)/n
    call require(result%job_ready .and. result%elastic == expected,'shared once and root overhead')
    call require(result%shared_free == 1600 .and. result%source == 'cgroup','visible ancestor')

    request = memory_request(demand=1000)
    identity%member = '/job'
    if (rank == 0) identity%member = ''
    call coordinate_memory(domain,data,identity,request,result)
    call require(result%shared_free == merge(unlimited,1600_int64,rank == 0),'root and descendant groups')

    ! task1 must not include task10. Both share the /job ceiling.
    identity%member = merge('/job/task1 ','/job/task10',mod(rank,2) == 0)
    call coordinate_memory(domain,data,identity,request,result)
    expected = 100/((n+1)/2)
    if (mod(rank,2) /= 0) expected = 700/(n/2)
    call require(result%elastic == expected,'overlapping groups')
    call check_water_fill()
    data%address_limit = 60
    data%virtual_size = 10
    request%shared = 5
    call coordinate_memory(domain,data,identity,request,result)
    call require(result%elastic == 20 .and. result%source == 'address_space','private mapping')
    if (rank == n-1) request%demand = 0
    call coordinate_memory(domain,data,identity,request,result)
    call require(result%elastic == merge(0,20,rank == n-1),'rank without columns')

    request = memory_request(demand=1000)
    if (rank == 0) request%mandatory = 25
    call coordinate_memory(domain,data,identity,request,result)
    call require(result%job_ready .and. result%deficit == 0,'exact private fit')
    if (rank == 0) request%mandatory = 26
    call coordinate_memory(domain,data,identity,request,result)
    call require(.not. result%job_ready .and. result%deficit == 1 .and. result%elastic == 0,'one byte short')
    if (rank == 0) call require(result%source == 'reserve_shortfall','reserve diagnosis')
    request%mandatory = 0
    data%address_limit = unlimited
    if (rank == n-1) data%address_limit = unknown
    call coordinate_memory(domain,data,identity,request,result)
    call require(.not. result%job_ready .and. result%elastic <= 0,'missing observation')
    data%address_limit = unlimited
    request%shared = 1
    if (rank == 0) request%mandatory = huge(0_int64)
    call coordinate_memory(domain,data,identity,request,result)
    call require(.not. result%job_ready,'overflow')

    request = memory_request(demand=3)
    call coordinate_memory(domain,data,identity,request,result)
    call require(result%elastic == 3 .and. result%source == 'rank_limit','explicit local cap')
    identity%member = ''
    data%scheduled = .true.
    call coordinate_memory(domain,data,identity,request,result)
    call require(.not. result%job_ready .and. result%elastic <= 0,'unverified quota')
    call check_baseline()
    data%scheduled = .false.
    identity%member = '/missing'
    data%address_limit = 10
    call coordinate_memory(domain,data,identity,request,result)
    call require(.not. result%job_ready .and. result%elastic == 0,'known zero with missing group')
    data%address_limit = unlimited
    if (n > 1) then
        identity%member = '/job'
        if (rank == 1) identity%hierarchy = 'different'
        call coordinate_memory(domain,data,identity,request,result)
        call require(.not. result%job_ready,'incompatible mount identities')
        identity%hierarchy = ''
        if (rank == 1) request%shared = 1
        call coordinate_memory(domain,data,identity,request,result)
        call require(.not. result%job_ready,'inconsistent shared requirements')
    end if

    ! Split one host into two logical domains (1+3 for the four-rank test).
    call mpi_comm_split(mpi_comm_world,merge(0,1,rank == 0),rank,partition)
    data%available = merge(120,600,rank == 0)
    request = memory_request(demand=1000)
    identity%member = '/job'
    call coordinate_memory(partition,data,identity,request,result)
    expected = 60
    if (rank /= 0) expected = 300/(n-1)
    call require(result%job_ready .and. result%elastic == expected,'heterogeneous domains')
    if (rank == n-1) then
        data%address_limit = 10
        request%mandatory = 7
    end if
    call coordinate_memory(partition,data,identity,request,result)
    call require(.not. result%job_ready .and. result%deficit == 7 .and. result%elastic == 0,'job-wide rejection')
    call mpi_comm_free(partition)
    call close_memory_domain(domain)
    call coordinate_memory(domain,data,identity,request,result)
    call require(.not. result%job_ready .and. result%source == 'inactive_domain','released domain')
    call mpi_finalize(status)
contains
    subroutine check_merge()
        use iso_fortran_env, only: real64
        use angular_output, only: angular_writer,angular_parent
        use angular_runs, only: merge_bytes
        use coefficient_staging, only: coefficient_channel,initialize_channels,seal_channels
        use angular_sort_budget, only: sort_limits
        use angular_merge_budget, only: merge_plan,measure_merge
        use angular_sort_budget_mpi, only: plan_mpi_merge
        type(angular_writer) :: writer
        type(angular_parent) :: parent
        type(coefficient_channel) :: data(31:32)
        type(merge_plan) :: plan
        type(sort_limits) :: old
        type(sort_policy) :: policy
        integer, allocatable :: col(:),pos(:),labels(:)
        real(real64), allocatable :: values(:)
        integer :: j,done,used
        integer(int64) :: live

        ! CSF communicator is already released. Only rank 0 has work.
        writer%header%rank = rank
        writer%shared_ranks = n
        writer%block = 2
        allocate(writer%current%labels(256))
        call initialize_channels(data,"fixture_merge",rank,2,11)
        if (rank == 0) then
            do j = 1,97
                call data(31)%append(1,1,217,real(j,real64))
                if (j <= 3) call data(32)%append(1,1,217,real(j,real64))
            end do
        end if
        call seal_channels(data)
        live = merge(220,0,rank == 0)
        old = sort_limits(applied=live+merge_bytes(2,11),source="host")
        policy = sort_policy(mode=auto_policy,cap=old%applied)
        call measure_merge(writer,parent,data,policy,old,plan,"slurm")
        call require(.not. plan%refresh .and. plan%live == live,"reuse within explicit cap")
        call plan_mpi_merge(domain,policy,plan,"slurm")
        call require(plan%source == "reuse" .and. plan%workspace <= policy%cap-live,"unchanged grant")
        policy%cap = unlimited
        call measure_merge(writer,parent,data,policy,sort_limits(applied=2*mib,source="unknown_headroom"), &
            plan,"unreadable")
        call require(plan%workspace <= merge_bytes(2,11),"emergency allowance never expands")
        call measure_merge(writer,parent,data,policy,old,plan,"slurm")
        call require(plan%refresh .eqv. (rank == 0),"only one local renewal request")
        call require(plan%pending == merge(1360,0,rank == 0),"unused slots and output segment")
        call plan_mpi_merge(domain,policy,plan,"slurm")
        call require(plan%source == "renewed","all ranks enter the same renewal")
        call require(plan%workspace == merge(merge_bytes(9,11),0_int64,rank == 0),"replace, never add grants")
        if (rank == 0) then
            call data(31)%merge_runs(2,31,plan%workspace)
            associate(r=>data(31)%runs)
                call require(r%final_inputs == 9 .and. r%passes == 0,"nine-way direct")
                call r%take_output(col,pos,labels,values)
                done = 0
                do while (done < 97)
                    call r%next(col,pos,labels,values,used)
                    do j = 1,used
                        call require(transfer(values(j),0_int64) == transfer(real(done+j,real64),0_int64),"stable order")
                    end do
                    done = done+used
                end do
            end associate
        end if
        ! A missing observation on renewal cannot expand the old allowance.
        plan = merge_plan(rank=rank,block=3,minimum=10,target=80,workspace=20,refresh=rank == n-1)
        call plan_mpi_merge(domain,policy,plan,"unreadable")
        call require(plan%workspace == 20 .and. plan%source == "previous_only","unknown renewal")
    end subroutine

    subroutine check_paged_merge(hybrid)
        use iso_fortran_env, only: real64
        use angular_output, only: angular_writer,angular_parent
        use coefficient_staging, only: coefficient_channel,initialize_channels
        use angular_page_pool, only: page_pool
        use angular_sort_budget, only: sort_limits
        use angular_merge_budget, only: merge_plan,measure_merge
        use angular_sort_budget_mpi, only: plan_mpi_merge
        type(angular_writer) :: writer
        type(angular_parent) :: parent
        logical, intent(in) :: hybrid
        type(coefficient_channel) :: data(31:32)
        type(page_pool) :: pages
        type(merge_plan) :: plan
        type(sort_limits) :: old
        type(sort_policy) :: policy
        integer, allocatable :: cols(:),pos(:),labels(:)
        real(real64), allocatable :: values(:)
        integer :: j,done,used
        character(48) :: path
        write(path,'("paged_",i0)') rank
        writer%header%rank = rank
        writer%shared_ranks = n
        writer%block = 3
        allocate(writer%current%labels(256))
        call initialize_channels(data,trim(path),rank,3,11,shared_ranks=n)
        old = sort_limits(applied=32768,source="host")
        policy = sort_policy(mode=auto_policy,cap=old%applied)
        call pages%start(data,policy,old,page_records=11)
        if (rank == 0) then
            do j = 1,2301
                call pages%append(data,31,1,1,217,real(j,real64))
            end do
            call pages%append(data,32,1,1,218,0.125_real64)
        end if
        call pages%freeze(data)
        call pages%seal(data,hybrid)
        call measure_merge(writer,parent,data,policy,old,plan,"slurm")
        call require(plan%live == pages%live,"pool capacity and directory charged once")
        call plan_mpi_merge(domain,policy,plan,"slurm")
        call require(plan%workspace+plan%live <= policy%cap,"paged cap")
        if (rank /= 0) then
            call require(plan%workspace == 0 .and. pages%live == 0,"empty page pool")
            return
        end if
        call require(data(31)%batches > 1 .and. plan%live == 20+pages%directory+data(31)%runs%resident_bytes(), &
            "resident plus index")
        call require(hybrid .eqv. (data(31)%runs%retained > 0),"MPI retained suffix")
        call data(31)%merge_runs(3,31,plan%workspace)
        associate(r=>data(31)%runs)
            call r%take_output(cols,pos,labels,values)
            done = 0
            do while (done < 2301)
                call r%next(cols,pos,labels,values,used)
                do j = 1,used
                    call require(transfer(values(j),0_int64) == transfer(real(done+j,real64),0_int64),"paged order")
                end do
                done = done+used
            end do
            call require(.not. allocated(r%frames),"paged stream close")
        end associate
    end subroutine

    subroutine check_water_fill()
        type(memory_request) :: needs
        type(snapshot) :: host
        type(group_identity) :: group
        integer(int64) :: wanted,total
        integer, parameter :: nested(*) = [50,10,90,450]
        if (n == 1) return
        host = snapshot(available=2000,address_limit=unlimited)
        group = group_identity(mount='fixture',member='/job')
        needs%demand = huge(0_int64)
        if (rank == 0) needs%demand = 0
        call coordinate_memory(domain,host,group,needs,result)
        wanted = 800/(n-1)
        if (rank <= mod(800,n-1)) wanted = wanted+1
        if (rank == 0) wanted = 0
        call require(result%job_ready .and. result%elastic == wanted,'empty rank and remainder')
        call mpi_allreduce(result%elastic,total,1,mpi_integer8,mpi_sum,domain)
        call require(total == 800,'parent conservation')
        needs%demand = huge(0_int64)
        if (rank == 0) host%address_limit = 100
        host%virtual_size = 0
        call coordinate_memory(domain,host,group,needs,result)
        wanted = merge(50,750/(n-1),rank == 0)
        call require(result%elastic == wanted,'private limit releases parent share')
        if (n /= 4) return
        ! rank 0 belongs directly to the parent, 1 and 2 share a child.
        host%available = 1200
        if (rank == 1 .or. rank == 2) group%member = '/job/task1'
        if (rank == 1) needs%demand = 10
        if (rank == 3) group%member = '/job/task10'
        call coordinate_memory(domain,host,group,needs,result)
        call require(result%elastic == nested(rank+1),'host and nested child saturation')
    end subroutine

    subroutine check_baseline()
        type(memory_request) :: needs
        type(snapshot) :: host
        type(group_identity) :: group
        host = snapshot(available=4096*mib,address_limit=unlimited,scheduled=.true.)
        group = group_identity(mount='fixture')
        needs = memory_request(demand=512*mib,baseline=slurm_baseline)
        call coordinate_memory(domain,host,group,needs,result)
        call require(result%job_ready .and. result%elastic == 64*mib .and. result%source == 'slurm_baseline' &
            .and. result%scope == 'unknown_headroom','unverified quota baseline')
        if (rank == 0) host%quota = 16*mib*n
        call coordinate_memory(domain,host,group,needs,result)
        call require(result%elastic == 8*mib,'quota can only tighten')
        host%quota = unknown
        host%address_limit = 0
        host%virtual_size = 0
        call coordinate_memory(domain,host,group,needs,result)
        call require(result%elastic == 0 .and. result%source == 'address_space','exhausted private space')
        host%address_limit = unlimited
        host%available = 200*n
        needs%mandatory = 10
        if (rank > 0) needs%demand = 0
        call coordinate_memory(domain,host,group,needs,result)
        call require(result%elastic == merge(90,0,rank == 0),'baseline cannot borrow idle shares')
        host%available = 20*n
        call coordinate_memory(domain,host,group,needs,result)
        call require(result%job_ready .and. result%elastic == 0 .and. result%source == 'host','no elastic headroom')
        host%available = 20*n-1
        call coordinate_memory(domain,host,group,needs,result)
        call require(.not. result%job_ready .and. result%deficit == 1,'one byte short on host')
        host%available = unknown
        call coordinate_memory(domain,host,group,needs,result)
        call require(.not. result%job_ready .and. result%elastic <= 0,'missing host is not unverified quota')
        host%available = 4096*mib
        group%member = '/missing'
        call coordinate_memory(domain,host,group,needs,result)
        call require(.not. result%job_ready .and. result%elastic <= 0,'missing group is not unlimited')
        group = group_identity()
        host%legacy_groups = .true.
        call coordinate_memory(domain,host,group,needs,result)
        call require(result%job_ready .and. result%elastic == merge(64*mib,0_int64,rank == 0),'v1 job')
        call require(result%shared_free == unknown,'v1 usage is not observed')
    end subroutine

    subroutine check_contractions()
        use angular_solver_input, only: angular_input
        use angular_contractions, only: reset_density_epochs, begin_density_epoch
        use contraction_budget, only: cache_budget,policy,density_policy,cache_local_ranks
        use mcp_density_contractions, only: plan_density_epoch
        type(mpi_comm) :: cache_domain
        integer :: report_mode
        allocate(angular_input%file%blocks(1))
        angular_input%file%header%rank = rank
        angular_input%file%header%rank_count = n
        angular_input%file%header%segment_capacity = 1
        associate(b=>angular_input%file%blocks(1))
            b%data_offset = 8
            b%directory_offset = 8
            b%block_end = 48
            if (rank == 0) then
                b%group_count = 1
                b%contribution_count = 1
                b%sparse_positions = 3
                b%local_columns = 2
                b%data_offset = 24
                b%directory_offset = 40
                b%block_end = 96
            end if
        end associate
        call reset_density_epochs(parallel=.true.)
        call require(policy%mode == auto_policy,'default MPI contraction policy')
        call open_memory_domain(cache_domain,report_mode,policy%mode,policy%cap,merge(1,0,density_policy == 'direct'))
        call begin_density_epoch()
        call plan_density_epoch(cache_domain)
        call require(cache_budget == merge(92,48,rank == 0) .or. cache_budget == 0,'per-rank density budget')
        call plan_density_epoch(cache_domain,'slurm')
        call require(cache_budget == merge(92,48,rank == 0),'unverified job retains group table')
        call require(cache_local_ranks == n,'density pressure recheck domain')
        call close_memory_domain(cache_domain)
        deallocate(angular_input%file%blocks)
    end subroutine

    subroutine require(condition,message)
        logical, intent(in) :: condition
        character(*), intent(in) :: message
        if (condition) return
        print *,rank,message,result%elastic,result%deficit,result%source
        call mpi_abort(mpi_comm_world,1)
    end subroutine
end program
