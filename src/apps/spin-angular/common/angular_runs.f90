! Private unformatted streams. A run covers consecutive source batches.
! Equal keys always take the left (earlier) run, including across frame boundaries.
module angular_runs
    use iso_fortran_env, only: int64,real64
    use iso_c_binding, only: c_char, c_int64_t, c_null_char
    use memory_budget, only: checked_product, checked_add, mib
    use ieee_arithmetic, only: ieee_is_finite
    use input_error_handling, only: fail_file_io
    use rangular_profile, only: record_stage,record_stage_seconds,stage_clock,stage_total
    implicit none (type, external)
    private
    public :: sorted_runs,stable_group,run_bytes,check_storage
    interface
        subroutine storage_available(path,bytes,descriptors) bind(c,name="angular_storage_available")
            import c_char,c_int64_t
            implicit none (type, external)
            character(kind=c_char), intent(in) :: path(*)
            integer(c_int64_t), intent(out) :: bytes,descriptors
        end subroutine
    end interface

    integer(int64), parameter :: trailer = 73124109_int64, overhead = 72_int64

    ! Per window, including all three integer fields and the coefficient.
    integer(int64), parameter :: window_bytes = 8*mib
    integer, parameter :: window_limit = int((window_bytes-mod(window_bytes,20_int64))/20)

    type :: frame_entry
        integer(int64) :: byte_pos,record_count
    end type

    type :: frame_slice
        integer(int64) :: header(8),head,column,position,label,value,tail
        integer :: count
        logical :: starts,ends
    end type

    type :: frame_state
        integer(int64) :: groups = 0, expected_groups = 0
        integer :: last_label = 0, last_position = 0
    end type

    ! A retained interval owns its original four arrays until the final
    ! merge takes them. It is never a frame in the private disk stream.
    type, public :: resident_interval
        integer(int64) :: first=0
        integer, allocatable :: columns(:),positions(:),labels(:)
        real(real64), allocatable :: values(:)
    end type
    integer(int64), parameter, public :: interval_bytes = storage_size(resident_interval(),kind=int64)/8

    type :: run_buffer
        type(frame_state) :: state
        integer, allocatable :: columns(:),positions(:),labels(:)
        real(real64), allocatable :: values(:)
        integer :: index = 1, used = 0
        integer(int64) :: first = 0, last = 0, cursor = 0
    end type

    ! One file unit shared by every input cursor. Keep the stream separate
    ! from the mutable heap so a refill never aliases the stream argument.
    type :: run_stream
        integer :: block,channel,capacity,unit
        integer :: window_capacity = 0
        logical :: variable = .false.
        integer(int64) :: frame_count = 0, total = 0
        type(frame_entry), allocatable :: frames(:)
        character(:), allocatable :: path
    contains
        procedure, private :: check
        procedure, private :: create
        procedure, private :: discard
        procedure :: directory_bytes
        procedure :: directory_request
        procedure :: stream_bytes
        procedure, private :: boundary
        procedure, private :: validate_directory
        procedure, private :: locate
        procedure, private :: write_window
        procedure, private :: read_window
    end type

    type :: merge_workspace
        type(run_buffer), allocatable :: input(:)
        integer, allocatable :: heap(:)
        integer :: active = 0
    end type

    type, extends(run_stream) :: sorted_runs
        type(stage_total) :: ordering,readback
        type(frame_state), private :: read_state
        type(merge_workspace), private :: work
        type(run_buffer), private :: output
        type(resident_interval), allocatable :: tail(:)
        integer(int64) :: retained=0, logical_count=0
        integer(int64) :: offset = 0,workspace_bytes = 0
        integer :: fan_in = 0, passes = 0, final_inputs = 0
    contains
        procedure :: resident_bytes
        procedure :: direct_bytes
        procedure :: start
        procedure :: append
        procedure :: write_sorted
        procedure, private :: write_batch
        procedure :: reserve_frame
        procedure :: finish
        procedure :: next
        procedure :: take_output
    end type

    integer, parameter, public :: max_fan = 64
    ! Include each allocated cursor (including array descriptors) and heap entry.
    integer(int64), parameter :: lane_bytes = (storage_size(run_buffer(),kind=int64)+storage_size(0))/8
    integer(int64), parameter, public :: radix_bytes = 256_int64*storage_size(0)/8
    public :: merge_bytes, choose_merge, merge_target
contains
    pure integer(int64) function merge_bytes(fan,window) result(bytes)
        integer, intent(in) :: fan,window
        bytes = -1
        if (fan < 0 .or. fan > max_fan .or. window < 1) return
        bytes = lane_bytes*fan+20_int64*(fan+1)*window
    end function

    pure integer(int64) function resident_bytes(self) result(bytes)
        class(sorted_runs), intent(in) :: self
        bytes = 0
        if (allocated(self%tail)) bytes = interval_bytes*size(self%tail,kind=int64)+20*self%retained
    end function

    ! The disk inputs and output need windows. In-memory inputs transfer
    ! their arrays and need only the same cursor and heap entry as a frame.
    pure integer(int64) function direct_bytes(self,window) result(bytes)
        class(sorted_runs), intent(in) :: self
        integer, intent(in) :: window
        bytes = -1
        if (.not. allocated(self%tail)) return
        if (self%frame_count < 0 .or. self%frame_count > max_fan-size(self%tail,kind=int64) .or. window < 1) return
        bytes = merge_bytes(int(self%frame_count),window)+lane_bytes*size(self%tail,kind=int64)
    end function

    pure integer function pass_count(runs,fan) result(passes)
        integer(int64), intent(in) :: runs
        integer, intent(in) :: fan
        integer(int64) :: left
        passes = 0
        left = runs
        do while (left > 1)
            left = 1+(left-1)/fan
            passes = passes+1
        end do
    end function

    ! At equal pass count prefer fewer cursors and larger sequential reads.
    pure integer function smallest_fan(runs,limit) result(fan)
        integer(int64), intent(in) :: runs
        integer, intent(in) :: limit
        integer :: passes
        passes = pass_count(runs,limit)
        do fan = 2,limit
            if (pass_count(runs,fan) == passes) return
        end do
    end function

    pure integer(int64) function merge_target(runs,window) result(bytes)
        integer(int64), intent(in) :: runs
        integer, intent(in) :: window
        bytes = 0
        if (runs > 1) bytes = merge_bytes(smallest_fan(runs,max_fan),window)
    end function

    pure subroutine choose_merge(runs,limit,bytes,fan,window)
        integer(int64), intent(in) :: runs,bytes
        integer, intent(in) :: limit
        integer, intent(out) :: fan,window
        integer :: k
        fan = 0
        window = 0
        if (runs < 2 .or. limit < 1 .or. bytes < merge_bytes(2,1)) return
        window = min(limit,window_limit)
        do k = int(min(runs,int(max_fan,int64))),2,-1
            if (merge_bytes(k,window) <= bytes) then
                fan = smallest_fan(runs,k)
                return
            end if
        end do
        fan = 2
        window = int((bytes-2*lane_bytes)/60)
    end subroutine

    pure integer(int64) function run_bytes(records,capacity) result(bytes)
        integer(int64), intent(in) :: records
        integer, intent(in) :: capacity
        bytes = -1
        if (capacity < 1 .or. records < 0) return
        bytes = 0
        if (records > 0) bytes = checked_add(checked_product(20_int64,records), &
            checked_product(overhead,1+(records-1)/capacity))
    end function

    subroutine check_storage(path,needed,files,block)
        character(*), intent(in) :: path
        integer(int64), intent(in) :: needed
        integer, intent(in) :: files,block
        character(128) :: message
        integer(int64) :: free,descriptors
        integer :: slash
        if (needed < 0) call fail_file_io("Angular runs",0,"Disk size overflow",block)
        slash = scan(path,"/",back=.true.)
        call storage_available(path(:slash)//"."//c_null_char,free,descriptors)
        if (free >= 0 .and. needed > free) then
            write(message,'(a,i0,a,i0)') "Disk bytes needed=",needed," available=",free
            call fail_file_io("Angular runs",0,trim(message),block)
        end if
        if (descriptors >= 0 .and. files > descriptors) &
            call fail_file_io("Angular runs",0,"Insufficient file descriptors",block)
    end subroutine

    subroutine check(self,status,operation)
        class(run_stream), intent(in) :: self
        integer, intent(in) :: status
        character(*), intent(in) :: operation
        if (status /= 0) call fail_file_io("Angular runs "//self%path,status,operation,self%block)
    end subroutine

    ! Keep merge runs on the selected file system but unlink them immediately.
    ! An interrupted MPI rank cannot leave named runs that block the next attempt.
    subroutine create(self,unit)
        use binary_stream_publish, only: stream_publication
        use binary_stream_codec, only: stream_error
        class(run_stream), intent(in) :: self
        integer, intent(out) :: unit
        type(stream_publication) :: file
        type(stream_error) :: error
        call file%create(self%path,unit,error)
        call file%discard(error)
        if (error%code /= 0) call self%check(error%code,error%operation//": "//error%message)
    end subroutine

    subroutine discard(self)
        class(run_stream), intent(in) :: self
        integer :: status
        close(self%unit,iostat=status)
        call self%check(status,"Remove merge stream")
    end subroutine

    pure integer(int64) function directory_bytes(self) result(bytes)
        class(run_stream), intent(in) :: self
        bytes = 0
        if (allocated(self%frames)) bytes = 16*size(self%frames,kind=int64)
    end function

    ! Peak increment, not net growth: the old allocation is still live.
    pure integer(int64) function directory_request(self) result(bytes)
        class(run_stream), intent(in) :: self
        bytes = 0
        if (.not. self%variable) return
        if (self%frame_count < self%directory_bytes()/16) return
        bytes = max(128_int64,2*self%directory_bytes())
    end function

    subroutine reserve_frame(self,available,success)
        class(sorted_runs), intent(inout) :: self
        integer(int64), intent(in) :: available
        logical, intent(out) :: success
        integer(int64) :: extra
        type(frame_entry), allocatable :: entries(:)
        integer :: status
        extra = self%directory_request()
        success = extra == 0
        if (success .or. extra > available .or. extra/16 > huge(0)) return
        allocate(entries(extra/16),stat=status)
        if (status /= 0) return
        if (self%frame_count > 0) entries(:self%frame_count) = self%frames(:self%frame_count)
        call move_alloc(entries,self%frames)
        success = .true.
    end subroutine

    pure integer(int64) function stream_bytes(self) result(bytes)
        class(run_stream), intent(in) :: self
        bytes = checked_add(checked_product(20_int64,self%total),checked_product(overhead,self%frame_count))
    end function

    ! Number of records before zero-based frame index. The same partition
    ! survives every merge pass, so no second frame table is required.
    integer(int64) function boundary(self,index) result(offset)
        class(run_stream), intent(in) :: self
        integer(int64), intent(in) :: index
        if (index < 0 .or. index > self%frame_count) call self%check(1,"Invalid frame index")
        if (index == self%frame_count) then
            offset = self%total
        else if (self%variable) then
            offset = (self%frames(index+1)%byte_pos-1-overhead*index)/20
        else
            offset = index*self%capacity
        end if
    end function

    subroutine validate_directory(self)
        class(run_stream), intent(in) :: self
        integer(int64) :: i,records,position,n
        if (.not. self%variable) return
        if (self%frame_count > self%directory_bytes()/16) call self%check(1,"Missing frame directory")
        records = 0
        position = 1
        do i = 1,self%frame_count
            n = self%frames(i)%record_count
            if (self%frames(i)%byte_pos /= position .or. n < 1 .or. n > self%capacity) &
                call self%check(1,"Invalid frame directory")
            records = checked_add(records,n)
            position = checked_add(position,overhead+20*n)
            if (min(position,records) < 0) call self%check(1,"Frame directory overflow")
        end do
        if (records /= self%total .or. position-1 /= self%stream_bytes()) call self%check(1,"Wrong directory length")
    end subroutine

    subroutine start(self,path,block,channel,capacity,variable,resident_only)
        class(sorted_runs), intent(out) :: self
        character(*), intent(in) :: path
        integer, intent(in) :: block,channel,capacity
        logical, optional, intent(in) :: variable,resident_only
        integer :: unit
        if (present(variable)) self%variable = variable
        self%path = path
        self%block = block
        self%channel = channel
        self%capacity = capacity
        self%window_capacity = min(capacity,window_limit)
        if (capacity < 1 .or. capacity >= huge(0)) call self%check(1,"Invalid frame capacity")
        if (present(resident_only)) then
            if (resident_only) return
        end if
        call check_storage(path,run_bytes(int(capacity,int64),capacity),1,block)
        call self%create(unit)
        self%unit = unit
    end subroutine

    subroutine append(self,columns,positions,labels,values,sort_status)
        class(sorted_runs), intent(inout) :: self
        integer, intent(inout) :: columns(:),positions(:),labels(:)
        real(real64), intent(inout) :: values(:)
        integer, optional, intent(out) :: sort_status
        integer(int64) :: started
        call check_batch(self,columns,positions,labels,values)
        started = stage_clock()
        call stable_group(columns,positions,labels,values,sort_status)
        if (present(sort_status)) then
            if (sort_status /= 0) return
        end if
        call self%ordering%add(started)
        call self%write_batch(columns,positions,labels,values)
    end subroutine

    subroutine check_batch(self,columns,positions,labels,values)
        class(sorted_runs), intent(in) :: self
        integer, intent(in) :: columns(:),positions(:),labels(:)
        real(real64), intent(in) :: values(:)
        if (size(labels) < 1 .or. size(labels) >= huge(0) .or. &
            any([size(columns),size(positions),size(values)] /= size(labels))) call self%check(1,"Invalid input batch")
        if (self%variable) then
            if (self%directory_request() /= 0) call self%check(1,"Frame directory not reserved")
            call check_storage(self%path,overhead+20*size(labels,kind=int64),0,self%block)
        else
            if (size(labels) > self%capacity) call self%check(1,"Oversized input batch")
            if (mod(self%total,int(self%capacity,int64)) /= 0) call self%check(1,"Premature tail batch")
        end if
        if (self%total > shiftr(huge(0_int64),7)-size(labels,kind=int64)) call self%check(1,"Run size overflow")
    end subroutine

    ! The page pool may have to spill an already sorted, unconsumed prefix.
    subroutine write_sorted(self,columns,positions,labels,values)
        class(sorted_runs), intent(inout) :: self
        integer, intent(in) :: columns(:),positions(:),labels(:)
        real(real64), intent(in) :: values(:)
        call check_batch(self,columns,positions,labels,values)
        call self%write_batch(columns,positions,labels,values)
    end subroutine

    subroutine write_batch(self,columns,positions,labels,values)
        class(sorted_runs), intent(inout) :: self
        integer, intent(in) :: columns(:),positions(:),labels(:)
        real(real64), intent(in) :: values(:)
        integer :: status
        integer(int64) :: last,after
        type(frame_slice) :: part
        type(frame_state) :: state
        last = self%total+size(labels,kind=int64)
        part = self%locate(self%total,last,self%total,size(labels))
        call self%write_window(self%unit,part,state,columns,positions,labels,values)
        if (self%variable) then
            inquire(unit=self%unit,pos=after,iostat=status)
            call self%check(status,"Measure appended frame")
            if (after /= part%tail+8) call self%check(1,"Short appended frame")
            self%frames(self%frame_count+1) = frame_entry(part%head,last-self%total)
            self%capacity = max(self%capacity,size(labels))
            self%window_capacity = min(self%capacity,window_limit)
        end if
        self%frame_count = self%frame_count+1
        self%total = last
    end subroutine

    ! All offsets come from the validated run extent, never from disk metadata.
    ! The directory locates variable frames. Legacy streams use fixed strides.
    function locate(self,first,last,offset,limit) result(part)
        class(run_stream), intent(in) :: self
        integer(int64), intent(in) :: first,last,offset
        integer, intent(in) :: limit
        type(frame_slice) :: part
        integer(int64) :: base,n,t,payload,low,high,mid

        if (limit < 1 .or. offset < first .or. offset >= last) call self%check(1,"Invalid frame window")
        if (offset == self%total) then
            ! New initial run, not visible to readers until the trailer is complete.
            base = offset
            n = last-offset
            part%head = checked_add(1_int64,self%stream_bytes())
        else if (self%variable) then
            low = 0
            high = self%frame_count
            do while (low+1 < high)
                mid = low+(high-low)/2
                if (self%boundary(mid) <= offset) then
                    low = mid
                else
                    high = mid
                end if
            end do
            base = self%boundary(low)
            n = self%frames(low+1)%record_count
            part%head = self%frames(low+1)%byte_pos
        else
            base = offset-mod(offset,int(self%capacity,int64))
            n = min(int(self%capacity,int64),last-base)
            part%head = checked_add(1_int64,run_bytes(base,self%capacity))
        end if
        t = offset-base
        if (base < first .or. n > last-base .or. t < 0 .or. t >= n) call self%check(1,"Invalid frame interval")
        part%count = int(min(n-t,int(limit,int64)))
        part%starts = t == 0
        part%ends = t+part%count == n
        ! n is at most a default-integer capacity. Check the furthest byte
        ! once to bound all four field positions and the trailer below.
        if (checked_add(part%head,overhead+20*n-1) < 0) call self%check(1,"Frame offset overflow")
        payload = part%head+64
        part%column = payload+4*t
        part%position = payload+4*n+4*t
        part%label = payload+8*n+4*t
        part%value = payload+12*n+8*t
        part%tail = payload+20*n
        part%header = [int(self%block,int64),int(self%channel,int64),first,last,base,n,0_int64,overhead+20*n]
    end function

    ! Count a continuing group once per disk frame, even across many windows.
    subroutine advance(state,part,labels,positions)
        type(frame_state), intent(inout) :: state
        type(frame_slice), intent(in) :: part
        integer, intent(in) :: labels(:),positions(:)
        integer :: n
        n = part%count
        if (part%starts) state%groups = 0
        if (part%starts .or. labels(1) /= state%last_label) state%groups = state%groups+1
        state%groups = state%groups+count(labels(2:n) /= labels(:n-1),kind=int64)
        state%last_label = labels(n)
        state%last_position = positions(n)
    end subroutine

    subroutine write_window(self,unit,part,state,columns,positions,labels,values)
        class(run_stream), intent(in) :: self
        integer, intent(in) :: unit,columns(:),positions(:),labels(:)
        real(real64), intent(in) :: values(:)
        type(frame_slice), intent(inout) :: part
        type(frame_state), intent(inout) :: state
        integer :: status,n

        n = part%count
        call advance(state,part,labels,positions)
        part%header(7) = state%groups
        if (part%starts .and. part%ends) then
            ! Initial spills and frames fitting one window stay sequential.
            ! Plan 0024 [pool-spill] Check for dirty-page throttling here before attributing low CPU to sorting.
            write(unit,pos=part%head,iostat=status) part%header,columns(:n),positions(:n),labels(:n),values(:n),trailer
        else
            ! Keep the original four contiguous fields. The group count is
            ! known only at frame end. Every subsequent write specifies POS.
            write(unit,pos=part%column,iostat=status) columns(:n)
            if (status == 0) write(unit,pos=part%position,iostat=status) positions(:n)
            if (status == 0) write(unit,pos=part%label,iostat=status) labels(:n)
            if (status == 0) write(unit,pos=part%value,iostat=status) values(:n)
            if (part%ends .and. status == 0) write(unit,pos=part%tail,iostat=status) trailer
            if (part%ends .and. status == 0) write(unit,pos=part%head,iostat=status) part%header
        end if
        call self%check(status,"Write sorted frame")
    end subroutine

    subroutine read_window(self,first,last,offset,state,columns,positions,labels,values,n)
        class(run_stream), intent(in) :: self
        integer(int64), intent(in) :: first,last,offset
        type(frame_state), intent(inout) :: state
        integer, intent(out) :: columns(:),positions(:),labels(:),n
        real(real64), intent(out) :: values(:)
        type(frame_slice) :: part
        integer(int64) :: header(8),marker
        integer :: status,limit

        limit = min(self%window_capacity,size(columns),size(positions),size(labels),size(values))
        part = self%locate(first,last,offset,limit)
        n = part%count
        if (part%starts) then
            if (part%ends) then
                read(self%unit,pos=part%head,iostat=status) header,columns(:n),positions(:n),labels(:n),values(:n),marker
            else
                read(self%unit,pos=part%head,iostat=status) header
            end if
            call self%check(status,"Read sorted frame")
            state%expected_groups = header(7)
            part%header(7) = header(7)
            if (any(header /= part%header) .or. header(7) < 1 .or. header(7) > header(6)) &
                call self%check(1,"Invalid frame metadata")
        end if
        if (.not. (part%starts .and. part%ends)) then
            read(self%unit,pos=part%column,iostat=status) columns(:n)
            if (status == 0) read(self%unit,pos=part%position,iostat=status) positions(:n)
            if (status == 0) read(self%unit,pos=part%label,iostat=status) labels(:n)
            if (status == 0) read(self%unit,pos=part%value,iostat=status) values(:n)
            if (part%ends .and. status == 0) read(self%unit,pos=part%tail,iostat=status) marker
            call self%check(status,"Read sorted window")
        end if
        call validate_payload(self,state,columns,positions,labels,values,n)
        call advance(state,part,labels,positions)
        if (part%ends) then
            if (marker /= trailer .or. state%groups /= state%expected_groups) call self%check(1,"Invalid frame metadata")
        end if
    end subroutine

    subroutine validate_payload(self,state,columns,positions,labels,values,n)
        class(run_stream), intent(in) :: self
        type(frame_state), intent(in) :: state
        integer, intent(in) :: columns(:),positions(:),labels(:),n
        real(real64), intent(in) :: values(:)
        ! Preserve ordering across both window and frame boundaries of one run.
        if (labels(1) < state%last_label .or. &
            (labels(1) == state%last_label .and. positions(1) < state%last_position) .or. &
            any(columns(:n) <= 0) .or. any(labels(:n) <= 0) .or. any(positions(:n) <= 0) .or. &
            any(.not. ieee_is_finite(values(:n))) .or. &
            any(labels(2:n) < labels(:n-1)) .or. &
            any(labels(2:n) == labels(:n-1) .and. positions(2:n) < positions(:n-1))) &
            call self%check(1,"Invalid frame payload")
    end subroutine

    ! Resident runs can join only a one-pass final merge. Check the complete
    ! source partition before consuming a byte or transferring ownership.
    subroutine begin_direct(self,budget)
        class(sorted_runs), intent(inout) :: self
        integer(int64), intent(in) :: budget
        integer(int64) :: length,first,minimum,started
        integer :: disk,fan,window,status,i,n

        minimum = self%direct_bytes(1)
        if (minimum < 0 .or. budget < minimum) call self%check(1,"Insufficient direct merge workspace")
        disk = int(self%frame_count)
        fan = disk+size(self%tail)
        if (disk > 0) then
            flush(self%unit,iostat=status)
            call self%check(status,"Flush sorted runs")
            inquire(unit=self%unit,size=length,iostat=status)
            call self%check(status,"Measure sorted runs")
            if (length /= self%stream_bytes()) call self%check(1,"Wrong run length")
        end if
        first = self%total
        do i = 1,size(self%tail)
            associate(part=>self%tail(i))
                if (part%first /= first .or. .not. allocated(part%labels) .or. .not. allocated(part%positions) .or. &
                    .not. allocated(part%columns) .or. .not. allocated(part%values)) call self%check(1,"Invalid tail interval")
                n = size(part%labels)
                if (n < 1 .or. n >= huge(0) .or. any([size(part%positions),size(part%columns),size(part%values)] /= n)) &
                    call self%check(1,"Invalid tail length")
                call validate_payload(self,frame_state(),part%columns,part%positions,part%labels,part%values,n)
                first = checked_add(first,int(n,int64))
            end associate
        end do
        if (first /= self%logical_count) call self%check(1,"Wrong tail coverage")
        window = int(min(int(self%window_capacity,int64),1+(budget-minimum)/(20*(disk+1))))
        do
            call allocate_windows(self%work,self%output,fan,window,status,disk)
            if (status == 0) exit
            if (window <= 1) call self%check(status,"Allocate direct merge windows")
            window = window/2
        end do
        self%fan_in = fan
        self%final_inputs = fan
        self%window_capacity = window
        self%workspace_bytes = self%direct_bytes(window)
        call report_windows(self)
        call record_stage_seconds("sort_merge_final_inputs",self%block,0.0_real64,int(fan,int64),self%channel,"direct")
        call record_stage_seconds("sort_merge_bytes",self%block,0.0_real64,0_int64,self%channel,"per_direction")
        started = stage_clock()
        call begin_group(self%run_stream,self%work,0_int64,self%frame_count,1_int64,self%tail)
        deallocate(self%tail)
        call self%readback%add(started)
    end subroutine

    subroutine finish(self,expected,workspace,materialize)
        class(sorted_runs), intent(inout) :: self
        integer(int64), intent(in) :: expected
        integer(int64), optional, intent(in) :: workspace
        logical, optional, intent(in) :: materialize
        type(frame_slice) :: part
        integer :: status,unit,fan,window
        integer(int64) :: width,first,last,offset,length,started,runs,budget,span,group,stop_frame
        logical :: direct

        if (checked_add(self%total,self%retained) /= expected .or. expected <= 0) &
            call self%check(1,"Wrong number of contributions")
        self%logical_count = expected
        call record_stage_seconds("sort_run_order",self%block,self%ordering%seconds,self%total,self%channel,"disk")
        call record_stage_seconds("sort_run_frames",self%block,0.0_real64,self%frame_count,self%channel,"disk")
        direct = .true.
        if (present(materialize)) direct = .not. materialize
        call self%validate_directory()
        ! Width counts original frames, not records. Runs have variable lengths.
        width = 1
        runs = self%frame_count
        window = self%window_capacity
        fan = 0
        budget = merge_bytes(2,window)
        if (present(workspace)) budget = workspace
        if (allocated(self%tail)) then
            if (.not. direct) call self%check(1,"Cannot materialize resident intervals")
            call begin_direct(self,budget)
            return
        end if
        if (runs > 1) then
            call choose_merge(runs,window,budget,fan,self%window_capacity)
            window = self%window_capacity
            if (fan == 0) call self%check(1,"Insufficient minimum merge workspace")
        else
            window = int(min(int(window,int64),expected,budget/20))
            if (window < 1) call self%check(1,"Insufficient readback workspace")
        end if
        ! No output has been touched. A retry releases even partial windows.
        do
            call allocate_windows(self%work,self%output,fan,window,status)
            if (status == 0) exit
            if (fan > 2) then
                fan = max(2,fan/2)
            else if (window > 1) then
                window = window/2
            else
                call self%check(status,"Allocate merge windows")
            end if
        end do
        self%fan_in = fan
        self%window_capacity = window
        self%workspace_bytes = merge_bytes(fan,window)
        call report_windows(self)
        do
            flush(self%unit,iostat=status)
            call self%check(status,"Flush sorted runs")
            inquire(unit=self%unit,size=length,iostat=status)
            call self%check(status,"Measure sorted runs")
            if (length /= self%stream_bytes()) call self%check(1,"Wrong run length")
            runs = 1+(self%frame_count-1)/width
            if (runs == 1) exit
            if (direct .and. runs <= fan) then
                self%final_inputs = int(runs)
                call record_stage_seconds("sort_merge_final_inputs",self%block,0.0_real64,runs,self%channel,"direct")
                started = stage_clock()
                call begin_group(self%run_stream,self%work,0_int64,self%frame_count,width)
                call self%readback%add(started)
                if (self%passes == 0) call record_stage_seconds("sort_merge_bytes",self%block,0.0_real64, &
                    0_int64,self%channel,"per_direction")
                return
            end if
            started = stage_clock()
            call check_storage(self%path,length,1,self%block)
            call self%create(unit)
            ! Only adjacent source intervals are combined. The final odd
            ! group can contain one run, but still gets the new metadata.
            span = min(self%frame_count,checked_product(width,int(fan,int64)))
            if (span <= 0) call self%check(1,"Merge width overflow")
            do group = 0_int64,self%frame_count-1,span
                stop_frame = min(self%frame_count,group+span)
                first = self%boundary(group)
                last = self%boundary(stop_frame)
                call begin_group(self%run_stream,self%work,group,stop_frame,width)
                offset = first
                do while (offset < last)
                    part = self%locate(first,last,offset,window)
                    associate(out=>self%output)
                        call pull(self%run_stream,self%work,out%columns,out%positions,out%labels,out%values,part%count)
                        call self%run_stream%write_window(unit,part,out%state,out%columns,out%positions,out%labels,out%values)
                    end associate
                    offset = offset+part%count
                end do
                if (self%work%active /= 0) call self%check(1,"Unconsumed merge input")
            end do
            flush(unit,iostat=status)
            call self%check(status,"Flush merge output")
            inquire(unit=unit,size=offset,iostat=status)
            call self%check(status,"Measure merge output")
            if (offset /= length) call self%check(1,"Wrong merge output length")
            call self%discard()
            self%unit = unit
            width = span
            self%passes = self%passes+1
            call record_stage("sort_merge_pass",self%block,started,expected,self%channel,"disk")
            call record_stage_seconds("sort_merge_bytes",self%block,0.0_real64,length,self%channel,"per_direction")
        end do
        self%work = merge_workspace()
    end subroutine

    subroutine report_windows(self)
        class(sorted_runs), intent(in) :: self
        call record_stage_seconds("sort_merge_workspace_bytes",self%block,0.0_real64,self%workspace_bytes, &
            self%channel,"allocated")
        call record_stage_seconds("sort_merge_window_bytes",self%block,0.0_real64,20_int64*self%window_capacity, &
            self%channel,"per_window")
        call record_stage_seconds("sort_merge_fan_in",self%block,0.0_real64,int(self%fan_in,int64),self%channel,"allocated")
    end subroutine

    subroutine allocate_windows(work,output,fan,n,status,disk)
        type(merge_workspace), intent(out) :: work
        type(run_buffer), intent(out) :: output
        integer, intent(in) :: fan,n
        integer, intent(out) :: status
        integer, optional, intent(in) :: disk
        integer :: i,windows
        windows = fan
        if (present(disk)) windows = disk
        allocate(work%input(fan),work%heap(fan),stat=status)
        if (status /= 0) return
        do i = 1,windows
            associate(lane=>work%input(i))
                allocate(lane%columns(n),lane%positions(n),lane%labels(n),lane%values(n),stat=status)
            end associate
            if (status /= 0) return
        end do
        allocate(output%columns(n),output%positions(n),output%labels(n),output%values(n),stat=status)
    end subroutine

    ! Transfer the already charged output window; never allocate a second
    ! set of arrays while the final input cursors remain live.
    subroutine take_output(self,columns,positions,labels,values)
        class(sorted_runs), intent(inout) :: self
        integer, allocatable, intent(out) :: columns(:),positions(:),labels(:)
        real(real64), allocatable, intent(out) :: values(:)
        call move_alloc(self%output%columns,columns)
        call move_alloc(self%output%positions,positions)
        call move_alloc(self%output%labels,labels)
        call move_alloc(self%output%values,values)
    end subroutine

    subroutine begin_group(stream,work,first,last,width,tail)
        type(run_stream), intent(in) :: stream
        type(merge_workspace), intent(inout) :: work
        integer(int64), intent(in) :: first,last,width
        type(resident_interval), optional, intent(inout) :: tail(:)
        integer :: i
        work%active = 0
        if (last > first) work%active = int(1+(last-first-1)/width)
        do i = 1,work%active
            associate(lane=>work%input(i))
                lane%first = stream%boundary(first+(i-1)*width)
                lane%last = stream%boundary(min(last,first+i*width))
                lane%cursor = lane%first
                lane%state = frame_state()
                call refill(stream,lane)
            end associate
            work%heap(i) = i
        end do
        if (present(tail)) then
            do i = 1,size(tail)
                work%active = work%active+1
                associate(lane=>work%input(work%active),part=>tail(i))
                    lane%first = part%first
                    lane%cursor = part%first
                    lane%used = size(part%labels)
                    lane%last = lane%first+lane%used
                    call move_alloc(part%columns,lane%columns)
                    call move_alloc(part%positions,lane%positions)
                    call move_alloc(part%labels,lane%labels)
                    call move_alloc(part%values,lane%values)
                end associate
                work%heap(work%active) = work%active
            end do
        end if
        do i = work%active/2,1,-1
            call sift_down(work,i)
        end do
    end subroutine

    subroutine refill(stream,lane)
        type(run_stream), intent(in) :: stream
        type(run_buffer), intent(inout) :: lane
        call stream%read_window(lane%first,lane%last,lane%cursor,lane%state,lane%columns,lane%positions, &
            lane%labels,lane%values,lane%used)
        lane%index = 1
    end subroutine

    ! Lane numbers follow original source intervals, not heap insertion
    ! order. Never compare coefficients or reorder equal-key duplicates.
    pure logical function precedes(work,a,b)
        type(merge_workspace), intent(in) :: work
        integer, intent(in) :: a,b
        integer :: left,right
        left = work%input(a)%labels(work%input(a)%index)
        right = work%input(b)%labels(work%input(b)%index)
        precedes = left < right .or. (left == right .and. a < b)
    end function

    pure subroutine sift_down(work,root)
        type(merge_workspace), intent(inout) :: work
        integer, intent(in) :: root
        integer :: i,child,lane
        i = root
        lane = work%heap(i)
        do while (2*i <= work%active)
            child = 2*i
            if (child < work%active) then
                if (precedes(work,work%heap(child+1),work%heap(child))) child = child+1
            end if
            if (precedes(work,lane,work%heap(child))) exit
            work%heap(i) = work%heap(child)
            i = child
        end do
        work%heap(i) = lane
    end subroutine

    subroutine pull(stream,work,columns,positions,labels,values,n)
        type(run_stream), intent(in) :: stream
        type(merge_workspace), intent(inout) :: work
        integer, intent(out) :: columns(:),positions(:),labels(:)
        real(real64), intent(out) :: values(:)
        integer, intent(in) :: n
        integer :: i,j
        do i = 1,n
            if (work%active < 1) call stream%check(1,"Short merge input")
            associate(lane=>work%input(work%heap(1)))
                j = lane%index
                columns(i) = lane%columns(j)
                positions(i) = lane%positions(j)
                labels(i) = lane%labels(j)
                values(i) = lane%values(j)
                lane%cursor = lane%cursor+1
                lane%index = j+1
                if (lane%cursor == lane%last) then
                    work%heap(1) = work%heap(work%active)
                    work%active = work%active-1
                else if (j < lane%used) then
                    if (lane%labels(j+1) == lane%labels(j)) cycle
                else
                    call refill(stream,lane)
                end if
            end associate
            if (work%active > 1) call sift_down(work,1)
        end do
    end subroutine

    subroutine next(self,columns,positions,labels,values,n)
        class(sorted_runs), intent(inout) :: self
        integer, intent(out) :: columns(:),positions(:),labels(:),n
        real(real64), intent(out) :: values(:)
        integer(int64) :: started
        type(frame_state) :: state
        character(6) :: source
        started = stage_clock()
        if (self%final_inputs > 0) then
            n = int(min(self%logical_count-self%offset,int(min(self%window_capacity,size(columns),size(positions), &
                size(labels),size(values)),int64)))
            if (n < 1) call self%check(1,"Invalid direct merge window")
            call pull(self%run_stream,self%work,columns,positions,labels,values,n)
        else
            state = self%read_state
            call self%read_window(0_int64,self%logical_count,self%offset,state,columns,positions,labels,values,n)
            self%read_state = state
        end if
        self%offset = self%offset+n
        call self%readback%add(started)
        if (self%offset == self%logical_count) then
            if (self%work%active /= 0) call self%check(1,"Long merge input")
            self%work = merge_workspace()
            self%output = run_buffer()
            if (allocated(self%frames)) deallocate(self%frames)
            if (self%frame_count > 0) call self%discard()
            source = "disk"
            if (self%retained > 0) source = merge("hybrid","slices",self%frame_count > 0)
            if (self%final_inputs > 0) call record_stage_seconds("sort_merge_direct",self%block, &
                self%readback%seconds,self%logical_count,self%channel,source)
            call record_stage_seconds("sort_scratch_readback",self%block,self%readback%seconds,self%logical_count, &
                self%channel,source)
        end if
    end subroutine

    ! New CSF pairs reserve nondecreasing positions at append time. Stable label
    ! passes therefore preserve both position order and the original order of
    ! repeated contributions. For a single heap parent group the key is position.
    subroutine stable_group(columns,positions,labels,values,sort_status)
        integer, intent(inout) :: columns(:),positions(:),labels(:)
        real(real64), intent(inout) :: values(:)
        integer, allocatable :: tmp_columns(:),tmp_positions(:),tmp_labels(:)
        real(real64), allocatable :: tmp_values(:)
        integer, optional, intent(out) :: sort_status
        integer :: n,status,shift
        if (present(sort_status)) sort_status = 0

        n = size(labels)
        if (n < 2) return
        allocate(tmp_columns(n),tmp_positions(n),tmp_labels(n),tmp_values(n),stat=status)
        if (status /= 0) then
            if (.not. present(sort_status)) call fail_file_io("Canonical grouping",status,"Cannot allocate channel workspace")
            sort_status = status
            return
        end if
        do shift = 0,16,16
            call scatter(shift,columns,positions,labels,values,tmp_columns,tmp_positions,tmp_labels,tmp_values)
            call scatter(shift+8,tmp_columns,tmp_positions,tmp_labels,tmp_values,columns,positions,labels,values)
        end do
    end subroutine

    subroutine scatter(shift,columns,positions,labels,values,out_columns,out_positions,out_labels,out_values)
        integer, intent(in) :: shift,columns(:),positions(:),labels(:)
        real(real64), intent(in) :: values(:)
        integer, intent(out) :: out_columns(:),out_positions(:),out_labels(:)
        real(real64), intent(out) :: out_values(:)
        integer :: cursor(0:255),digit,i,target,first,count

        cursor = 0
        do i = 1,size(labels)
            digit = ibits(labels(i),shift,8)
            cursor(digit) = cursor(digit)+1
        end do
        first = 1
        do digit = 0,255
            count = cursor(digit)
            cursor(digit) = first
            first = first+count
        end do
        do i = 1,size(labels)
            digit = ibits(labels(i),shift,8)
            target = cursor(digit)
            out_columns(target) = columns(i)
            out_positions(target) = positions(i)
            out_labels(target) = labels(i)
            out_values(target) = values(i)
            cursor(digit) = target+1
        end do
    end subroutine
end module angular_runs
