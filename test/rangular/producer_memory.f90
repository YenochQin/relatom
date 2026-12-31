! Compile the same fixed requests against both the compact and full MPI interfaces.
program producer_memory
    use iso_fortran_env, only: int64
    use mpi_f08, only: mpi_comm, mpi_finalize, mpi_max_processor_name, mpi_success
    use mpi_runtime, only: initialize_mpi_runtime
    use memory_budget, only: unlimited, unknown
    use memory_settings, only: auto_policy, report_policy, fixed_policy
    use memory_snapshot, only: snapshot, group_identity
    use mpi_memory_budget, only: memory_request, memory_grant, coordinate_memory, open_memory_domain, close_memory_domain
    implicit none (type, external)

    type(mpi_comm) :: domain
    type(memory_request) :: request
    type(memory_grant) :: result
    type(snapshot) :: data
    type(group_identity) :: identity
    integer :: rank,ranks,length,status
    character(mpi_max_processor_name) :: processor

    call initialize_mpi_runtime(rank,ranks,processor,length)
    call open_memory_domain(domain,policy=auto_policy,cap=unlimited)
    data = snapshot(available=2000,address_limit=unlimited)
    identity = group_identity(mount='fixture',member='/job')
    request = memory_request(mandatory=10,pending=2,demand=1000,shared=40,shared_pending=4)
    if (rank == 0) request%mandatory = 50
    call coordinate_memory(domain,data,identity,request,result)
    ! The job has 1600 B free. Reserve half, charge shared storage once.
    if (.not.result%job_ready .or. result%elastic /= (800-44-40-12*ranks)/ranks) error stop 'shared budget'
    if (result%shared_free /= 1600 .or. result%source /= 'cgroup') error stop 'job scope'

    ! Siblings with a common lexical prefix must have distinct limits.
    identity%member = merge('/job/task1 ','/job/task10',mod(rank,2)==0)
    request = memory_request(demand=1000)
    call coordinate_memory(domain,data,identity,request,result)
    if (mod(rank,2)==0) then
        if (result%elastic /= 100/((ranks+1)/2)) error stop 'task1 limit'
    else
        if (result%elastic /= 700/(ranks/2)) error stop 'task10 limit'
    end if

    data%address_limit = 60
    data%virtual_size = 10
    if (rank==0) request%mandatory = 25
    call coordinate_memory(domain,data,identity,request,result)
    if (.not.result%job_ready .or. result%deficit /= 0) error stop 'exact fit'
    if (rank==0) request%mandatory = 26
    call coordinate_memory(domain,data,identity,request,result)
    if (result%job_ready .or. result%deficit /= 1 .or. result%elastic /= 0) error stop 'one byte short'
    if (rank==0 .and. result%source /= 'reserve_shortfall') error stop 'shortfall reason'

    request%mandatory = 0
    if (rank==ranks-1) data%address_limit = unknown
    call coordinate_memory(domain,data,identity,request,result)
    if (result%job_ready .or. result%elastic > 0) error stop 'unknown address limit'
    call close_memory_domain(domain)
    ! In report mode without a report request there is no shared communicator.
    call open_memory_domain(domain,policy=report_policy,cap=unlimited)
    call coordinate_memory(domain,data,identity,request,result)
    if (result%source/='inactive_domain' .or. result%job_ready) error stop 'report domain'
    call close_memory_domain(domain)

    ! Indivisible bytes go to the first active rank. A saturated sibling
    ! releases its unused share without changing the domain reserve.
    call open_memory_domain(domain,policy=fixed_policy,cap=1000_int64)
    data = snapshot(available=2*(17_int64*ranks+1),address_limit=unlimited)
    identity = group_identity(mount='fixture')
    request = memory_request(demand=500)
    call coordinate_memory(domain,data,identity,request,result)
    if (result%elastic/=merge(18,17,rank==0) .or. result%source/='host') error stop 'remainder'
    if (ranks>1) then
        if (rank==0) request%demand=1
        call coordinate_memory(domain,data,identity,request,result)
        if (rank==0 .and. result%elastic/=1) error stop 'saturation'
        if (rank>0 .and. result%elastic/=17*ranks/(ranks-1)+merge(1,0,rank<=mod(17*ranks,ranks-1))) &
            error stop 'redistribution'
    end if

    data%scheduled = .true.
    request = memory_request(demand=500,baseline=11)
    call coordinate_memory(domain,data,identity,request,result)
    if (.not.result%job_ready .or. result%elastic/=11 .or. result%source/='slurm_baseline') error stop 'job cap'
    request%baseline = unknown
    call coordinate_memory(domain,data,identity,request,result)
    if (result%job_ready .or. result%source/='unknown_headroom') error stop 'unverified quota'
    data%legacy_groups = .true.
    identity = group_identity()
    request%baseline = 7
    call coordinate_memory(domain,data,identity,request,result)
    if (.not.result%job_ready .or. result%elastic/=7 .or. result%shared_free/=unknown) error stop 'legacy job'
    call close_memory_domain(domain)
    call mpi_finalize(status)
    if (status /= mpi_success) error stop 'MPI_Finalize'
end program
