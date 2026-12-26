! Exercise the actual per-channel stream reader and compact column builder
! with synthetic data. No angular kernels or radial solvers are used.
program angular_staging_probe
    use iso_fortran_env, only: int64, real64
    use binary_stream_writer, only: stream_writer, require_stream
    use angular_runs, only: stable_group,run_bytes,check_storage
    use angular_sort_budget, only: capacity_for_bytes,sort_policy,sort_limits,channel_capacity,auto_policy,fixed_policy
    use memory_budget, only: mib, unknown
    use angular_staging_config, only: batch_capacity
    use angular_columns, only: sparse_columns, serial_fits
    use coefficient_staging, only: coefficient_channel, initialize_channels, seal_channels, load_sort_input
    implicit none (type, external)
    type(coefficient_channel) :: buffers(31:33)
    type(sparse_columns) :: structure
    type(stream_writer), target :: sink
    character(32) :: scenario
    integer :: capacity, n, i, channel, unit, used, parent, input_ends(3), input_rows(6)
    integer, allocatable :: columns(:), positions(:), labels(:)
    real(real64), allocatable :: values(:)
    integer(int64) :: length, expected_batches
    logical :: exists

    call get_command_argument(1,scenario)
    read(*,*) capacity,n
    if (scenario == "storage-shortfall") then
        call check_storage("fixture",huge(0_int64),0,2)
        error stop "disk limit ignored"
    end if
    if (scenario == "storage-descriptors") then
        call check_storage("fixture",0_int64,huge(0),2)
        error stop "descriptor limit ignored"
    end if
    if (scenario == "adaptive-callback") then
        block
            type(coefficient_channel), allocatable :: active(:)
            allocate(active(31:32))
            call initialize_channels(active,"fixture",0,2,1,limit=2,adaptive=.true.)
            if (.not.associated(active(31)%sample_room)) error stop "Missing adaptive growth callback"
            call active(31)%append(1,1,217,1.0_real64)
            call active(31)%append(2,2,217,0.5_real64)
            call seal_channels(active)
            if (active(31)%appended /= 2) error stop "Adaptive growth lost a record"
        end block
        print *, "verified"
        stop
    end if
    if (scenario == "multi-growth") then
        call verify_multi_growth()
        print *, "verified"
        stop
    end if
    if (index(scenario,"canonical") == 1) then
        call verify_canonical()
        print *, "verified"
        stop
    end if
    call initialize_channels(buffers,"fixture",0,2,capacity)
    do i = 1, n
        call buffers(31)%append(i,2*i,217,coefficient(i))
        if (i <= capacity) call buffers(33)%append(i,2*i,217,coefficient(i))
    end do
    call seal_channels(buffers)
    expected_batches = 0
    if (n > capacity) expected_batches = (n+capacity-1)/capacity
    if (buffers(31)%batches /= expected_batches .or. any(buffers(32:)%batches /= 0)) error stop "spill policy"
    unit = buffers(31)%runs%unit
    select case (scenario)
    case ("header")
        write(unit,pos=1) -1_int64
    case ("length")
        write(unit,pos=41) int(capacity+1,int64)
    case ("sequence")
        write(unit,pos=33) 1_int64
    case ("footer")
        inquire(unit=unit,size=length)
        write(unit,pos=length-7) -1_int64
    case ("trailing")
        write(unit) "!"
    case ("short")
        read(unit,pos=1) i
        endfile(unit)
    case ("state")
        call buffers(31)%append(1,1,1,0.0_real64)
    case ("count")
        buffers(31)%appended = n+1
    end select
    do channel = 31, 33
        if (channel == 31) then
            i = n
        else
            i = merge(0,min(n,capacity),channel == 32)
        end if
        if (buffers(channel)%batches > 0) then
            call buffers(channel)%merge_runs(2,channel)
            allocate(columns(n),positions(n),labels(n),values(n))
            i = 1
            do while (i <= n)
                call buffers(channel)%runs%next(columns(i:),positions(i:),labels(i:),values(i:),used)
                i = i+used
            end do
        else
            call load_sort_input(channel,2,i,columns,positions,labels,values,buffers(channel))
        end if
        do i = 1, size(values)
            if (columns(i) /= i .or. positions(i) /= 2*i .or. labels(i) /= 217) error stop "fields"
            if (transfer(values(i),0_int64) /= transfer(coefficient(i),0_int64)) error stop "bits"
        end do
        inquire(file=buffers(channel)%path,exist=exists)
        if (exists) error stop "leaked scratch"
    end do

    if (.not. serial_fits(3,6) .or. serial_fits(3,5) .or. serial_fits(huge(0),huge(0))) error stop "Sparse limit"
    call structure%initialize(1,0,1,3,6)
    call structure%append(1,1,1)
    call structure%append(2,2,2)
    call structure%append(3,1,3)
    if (scenario == "row") call structure%append(3,1,4)
    if (scenario == "diagonal") call structure%finish(3)
    call structure%append(3,3,4)
    call structure%finish(4)
    if (any(structure%ends /= [1,2,4]) .or. any(structure%rows(:4) /= [1,2,1,3])) error stop "Sparse rows"

    open(newunit=parent,status="scratch",access="stream",form="unformatted")
    open(newunit=unit,status="scratch",access="stream",form="unformatted")
    write(parent) 2,4,1,2,3,4
    if (scenario == "prefix") write(parent,pos=17) 0
    ! Rank 1 owns columns 2,4,6. The first two are retained.
    call sink%attach(unit)
    call structure%initialize(2,1,2,6,capacity,sink,1_int64)
    call structure%restore_prefix(parent,1_int64,2_int64,4_int64)
    call structure%append(6,2,5)
    call structure%append(6,6,6)
    call structure%finish(6)
    call sink%release_unit()
    call require_stream(sink)
    write(unit,pos=1) structure%ends
    read(unit,pos=1) input_ends,input_rows
    if (any(input_ends /= [2,4,6]) .or. any(input_rows /= [1,2,3,4,2,6])) error stop "indexed layout"
    call structure%initialize(3,3,4,1,capacity,sink,1_int64)
    call structure%finish(0)
    close(parent)
    close(unit)
    print *, "verified"
contains
    subroutine verify_multi_growth()
        type(coefficient_channel) :: active(31:39)
        integer :: item,j,limit
        integer(int64) :: bytes
        limit = capacity_for_bytes(9,128*mib)
        call initialize_channels(active,"fixture",0,2,4096,limit=limit)
        do item = 1,300000
            do j = 31,39
                call active(j)%append(item,item,217,coefficient(item))
            end do
        end do
        bytes = 0
        do j = 31,39
            bytes = bytes+4_int64*(size(active(j)%columns)+size(active(j)%positions)+size(active(j)%labels)) &
                +8_int64*size(active(j)%values)
        end do
        if (bytes <= 64*mib .or. bytes+100_int64*limit > 128*mib) error stop "live array budget"
        if (any(active%batches /= 0)) error stop "unexpected multi-channel spill"
        print *, "live bytes",bytes
    end subroutine

    subroutine verify_canonical()
        integer :: item,used,key,expected,offset
        type(sort_limits) :: limits
        integer(int64) :: grant,live
        type(sort_policy) :: policy
        integer, parameter :: keys(5) = [65537,1,65537,16777217,257]
        integer, parameter :: ascending(4) = [1,257,65537,16777217]
        if (scenario == "canonical-large") then
            ! Use one hot channel. Check each emitted field and each coefficient
            ! bit against the same oracle on every path, including the tail.
            grant = merge(unknown,1024*mib,capacity == 0)
            policy%mode = merge(fixed_policy,auto_policy,capacity == 64)
            capacity = channel_capacity(9,1,0,2,policy,limits,grant,"fixture")
            call initialize_channels(buffers,"fixture",0,2,min(4096,capacity),limit=capacity)
        else if (scenario == "canonical-budget") then
            capacity = capacity_for_bytes(9,int(capacity,int64)*mib)
            if (run_bytes(300000_int64,239674) /= 6000144) error stop "run length"
            call initialize_channels(buffers,"fixture",0,2,4096,limit=capacity)
        else if (scenario == "canonical-grow") then
            call initialize_channels(buffers,"fixture",0,2,1,limit=capacity)
        else
            call initialize_channels(buffers,"fixture",0,2,capacity)
        end if
        do item = 1,n
            call buffers(31)%append(item,1+(item-1)/8,keys(1+mod(item-1,5)),coefficient(item))
        end do
        if (scenario == "canonical-large") then
            live = 4_int64*(size(buffers(31)%columns)+size(buffers(31)%positions)+size(buffers(31)%labels)) &
                +8_int64*size(buffers(31)%values)
            if ((live > 64*mib) .neqv. (limits%applied > 64*mib)) error stop "large resident array"
            if (grant == unknown .and. capacity /= batch_capacity) error stop "unknown allowance"
            write(*,'(*(g0))') "live_B=",live," capacity=",capacity
        end if
        call seal_channels(buffers)
        if ((n > capacity) .neqv. (buffers(31)%batches > 0)) error stop "unexpected spill decision"
        if (n > capacity) then
            if (scenario == "canonical-header") write(buffers(31)%runs%unit,pos=1) -1_int64
            if (scenario == "canonical-extra") write(buffers(31)%runs%unit) "!"
            call buffers(31)%merge_runs(2,31)
            allocate(columns(capacity),positions(capacity),labels(capacity),values(capacity))
        else
            call load_sort_input(31,2,n,columns,positions,labels,values,buffers(31))
            call stable_group(columns,positions,labels,values)
        end if
        used = n
        if (n > capacity) used = 0
        offset = 0
        expected = 0
        do key = 1,size(ascending)
            do item = 1,n
                if (keys(1+mod(item-1,5)) /= ascending(key)) cycle
                if (offset == used) then
                    call buffers(31)%runs%next(columns,positions,labels,values,used)
                    offset = 0
                end if
                offset = offset+1
                expected = expected+1
                if (columns(offset) /= item .or. positions(offset) /= 1+(item-1)/8 .or. &
                    labels(offset) /= ascending(key)) error stop "canonical emission order"
                if (transfer(values(offset),0_int64) /= transfer(coefficient(item),0_int64)) &
                    error stop "canonical coefficient bits"
            end do
        end do
        if (expected /= n .or. offset /= used) error stop "canonical length"
        if (n > capacity .and. buffers(31)%runs%offset /= n) error stop "canonical tail"
    end subroutine

    real(real64) function coefficient(index)
        integer, intent(in) :: index
        coefficient = merge(-0.0_real64,real(index,real64),mod(index,2)==0)
    end function
end program angular_staging_probe
