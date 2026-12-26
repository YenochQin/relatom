! Exercise the actual per-channel stream reader and compact column builder
! with synthetic data. No angular kernels or radial solvers are used.
program angular_staging_probe
    use iso_fortran_env, only: int64, real64
    use binary_stream_writer, only: stream_writer, require_stream
    use angular_runs, only: stable_group,run_bytes,check_storage,sorted_runs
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
    if (index(scenario,"window") == 1) then
        call verify_windows()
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
    ! Check the original four contiguous fields independently of the new
    ! decoder. Deliberately split one group and equal positions across windows.
    subroutine verify_windows()
        type(sorted_runs) :: runs
        integer :: first,j,m,limit,done
        integer(int64) :: header(8),marker,at,bytes
        integer, parameter :: width = 11, window = 3
        integer :: col(width),pos(width),key(width)
        real(real64) :: val(width)
        if (capacity /= width .or. n < 1) error stop "window fixture"
        call runs%start("fixture",2,31,width)
        runs%window_capacity = window
        do first = 1,n,width
            m = min(width,n-first+1)
            do j = 1,m
                col(j) = first+j-1
                pos(j) = (col(j)+1)/2
                key(j) = 217
                val(j) = coefficient(col(j))
            end do
            call runs%append(col(:m),pos(:m),key(:m),val(:m))
        end do
        call runs%finish(int(n,int64),materialize=.true.)
        inquire(unit=runs%unit,size=bytes)
        if (bytes /= 20_int64*n+72_int64*((n+width-1)/width)) error stop "window stream length"
        at = 1
        do first = 1,n,width
            m = min(width,n-first+1)
            read(runs%unit,pos=at) header,col(:m),pos(:m),key(:m),val(:m),marker
            if (any(header /= [2,31,0,n,first-1,m,1,72+20*m]) .or. marker /= 73124109_int64) &
                error stop "window stream metadata"
            do j = 1,m
                if (col(j) /= first+j-1 .or. pos(j) /= (first+j)/2 .or. key(j) /= 217 .or. &
                    transfer(val(j),0_int64) /= transfer(coefficient(first+j-1),0_int64)) error stop "window fields"
            end do
            at = at+72+20*m
        end do

        ! Each damaged slice is locally ordered. Only the carried state can
        ! detect a decrease at the exact window or frame boundary.
        select case(scenario)
        case("window-label")
            write(runs%unit,pos=65+8*width+4*window) 216
        case("window-position")
            write(runs%unit,pos=65+4*width+4*window) 1
        case("window-frame")
            write(runs%unit,pos=65+72+20*width+8*width) 216
        case("window-groups")
            write(runs%unit,pos=49) 2_int64
        case("window-length")
            write(runs%unit,pos=41) huge(0_int64)
        case("window-footer")
            write(runs%unit,pos=bytes-7) -1_int64
        case("window-short")
            read(runs%unit,pos=bytes-16) j
            endfile(runs%unit)
        end select
        done = 0
        do while (done < n)
            ! The caller may supply a still smaller window, even mid-frame.
            limit = merge(1,width,done == 6 .and. scenario == "window")
            call runs%next(col(:limit),pos,key,val,m)
            if (m /= min(limit,window,width-mod(done,width),n-done)) error stop "window extent"
            do j = 1,m
                if (col(j) /= done+j .or. pos(j) /= (done+j+1)/2 .or. key(j) /= 217 .or. &
                    transfer(val(j),0_int64) /= transfer(coefficient(done+j),0_int64)) error stop "window result"
            end do
            done = done+m
        end do
        if (runs%offset /= n) error stop "window end"
    end subroutine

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
        use angular_runs, only: merge_bytes,merge_target,choose_merge
        integer :: fan,window,passes
        integer(int64) :: batches,available,left
        logical :: materialize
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
            if (scenario == "canonical-window") buffers(31)%runs%window_capacity = 3
            if (index(scenario,"canonical-k") == 1) then
                batches = buffers(31)%batches
                buffers(31)%runs%window_capacity = 3
                available = merge_target(batches,3)
                materialize = scenario == "canonical-k-disk"
                select case(scenario)
                case("canonical-k-four")
                    available = merge_bytes(4,3)
                case("canonical-k-tight")
                    available = merge_bytes(2,1)
                case("canonical-k-short")
                    available = merge_bytes(2,1)-1
                case("canonical-k-corrupt")
                    inquire(unit=buffers(31)%runs%unit,size=length)
                    write(buffers(31)%runs%unit,pos=length-7) -1_int64
                end select
                call buffers(31)%merge_runs(2,31,available,materialize)
                call choose_merge(batches,3,available,fan,window)
                if (scenario == "canonical-k" .and. batches <= 64 .and. fan /= batches) error stop "fan"
                if (batches == 65 .and. scenario == "canonical-k" .and. fan /= 9) error stop "smallest fan"
                if (scenario == "canonical-k-four" .and. batches == 5 .and. fan /= 3) error stop "fan tie"
                if (scenario == "canonical-k-tight" .and. (fan /= 2 .or. window /= 1)) error stop "minimum"
                left = batches
                passes = 0
                do while (left > fan .or. (materialize .and. left > 1))
                    left = 1+(left-1)/fan
                    passes = passes+1
                end do
                associate(r=>buffers(31)%runs)
                    if (r%workspace_bytes > available .or. r%fan_in /= fan) error stop "workspace"
                    if (r%passes /= passes .or. r%final_inputs /= merge(0_int64,left,materialize)) &
                        error stop "merge passes"
                end associate
            else
                call buffers(31)%merge_runs(2,31)
            end if
            used = buffers(31)%runs%window_capacity
            if (20_int64*used > 8*mib .or. used > capacity) error stop "merge budget"
            call buffers(31)%runs%take_output(columns,positions,labels,values)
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
