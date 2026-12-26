! Private unformatted streams. A run covers consecutive source batches.
! Equal keys always take the left (earlier) run, including across frame boundaries.
module angular_runs
    use iso_fortran_env, only: int64,real64
    use iso_c_binding, only: c_char, c_int64_t, c_null_char
    use memory_budget, only: checked_product, checked_add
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

    type :: sorted_runs
        type(stage_total) :: ordering,readback
        integer :: block,channel,capacity,unit
        integer(int64) :: total = 0,offset = 0
        character(:), allocatable :: path
    contains
        procedure :: start
        procedure :: append
        procedure :: finish
        procedure :: next
        procedure, private :: check
        procedure, private :: create
        procedure, private :: discard
        procedure, private :: write_frame
        procedure, private :: read_frame
    end type

    type :: frame
        integer, allocatable :: columns(:),positions(:),labels(:)
        real(real64), allocatable :: values(:)
        integer :: index = 1
        integer(int64) :: cursor = 0
    end type
contains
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
        class(sorted_runs), intent(in) :: self
        integer, intent(in) :: status
        character(*), intent(in) :: operation
        if (status /= 0) call fail_file_io("Angular runs "//self%path,status,operation,self%block)
    end subroutine

    ! Keep merge runs on the selected file system but unlink them immediately.
    ! An interrupted MPI rank cannot leave named runs that block the next attempt.
    subroutine create(self,unit)
        use binary_stream_publish, only: stream_publication
        use binary_stream_codec, only: stream_error
        class(sorted_runs), intent(in) :: self
        integer, intent(out) :: unit
        type(stream_publication) :: file
        type(stream_error) :: error
        call file%create(self%path,unit,error)
        call file%discard(error)
        if (error%code /= 0) call self%check(error%code,error%operation//": "//error%message)
    end subroutine

    subroutine discard(self)
        class(sorted_runs), intent(in) :: self
        integer :: status
        close(self%unit,iostat=status)
        call self%check(status,"Remove merge stream")
    end subroutine

    subroutine start(self,path,block,channel,capacity)
        class(sorted_runs), intent(out) :: self
        character(*), intent(in) :: path
        integer, intent(in) :: block,channel,capacity
        integer :: unit
        self%path = path
        self%block = block
        self%channel = channel
        self%capacity = capacity
        if (capacity < 1 .or. capacity >= huge(0)) call self%check(1,"Invalid frame capacity")
        call check_storage(path,run_bytes(int(capacity,int64),capacity),1,block)
        call self%create(unit)
        self%unit = unit
    end subroutine

    subroutine append(self,columns,positions,labels,values)
        class(sorted_runs), intent(inout) :: self
        integer, intent(inout) :: columns(:),positions(:),labels(:)
        real(real64), intent(inout) :: values(:)
        integer(int64) :: last,started
        if (size(labels) < 1 .or. size(labels) > self%capacity .or. &
            any([size(columns),size(positions),size(values)] /= size(labels))) call self%check(1,"Invalid input batch")
        if (mod(self%total,int(self%capacity,int64)) /= 0) call self%check(1,"Premature tail batch")
        if (self%total > shiftr(huge(0_int64),7)-size(labels,kind=int64)) call self%check(1,"Run size overflow")
        last = self%total+size(labels,kind=int64)
        started = stage_clock()
        call stable_group(columns,positions,labels,values)
        call self%ordering%add(started)
        call self%write_frame(self%unit,self%total,last,self%total,columns,positions,labels,values)
        self%total = last
    end subroutine

    ! Eight int64 fields and one trailer per frame. All frames except the
    ! channel tail have exactly capacity entries. No resident run directory.
    subroutine write_frame(self,unit,first,last,offset,columns,positions,labels,values)
        class(sorted_runs), intent(in) :: self
        integer, intent(in) :: unit,columns(:),positions(:),labels(:)
        integer(int64), intent(in) :: first,last,offset
        real(real64), intent(in) :: values(:)
        integer :: status,n
        integer(int64) :: groups
        n = size(labels)
        if (n < 1 .or. n /= min(last-offset,int(self%capacity,int64))) call self%check(1,"Bad frame size")
        groups = 1+count(labels(2:) /= labels(:n-1))
        write(unit,iostat=status) int(self%block,int64),int(self%channel,int64),first,last,offset, &
            int(n,int64),groups,overhead+20_int64*n,columns,positions,labels,values,trailer
        call self%check(status,"Write sorted frame")
    end subroutine

    subroutine read_frame(self,first,last,offset,columns,positions,labels,values)
        class(sorted_runs), intent(in) :: self
        integer(int64), intent(in) :: first,last,offset
        integer, intent(out) :: columns(:),positions(:),labels(:)
        real(real64), intent(out) :: values(:)
        integer(int64) :: header(8),marker,location,groups
        integer :: status,n
        location = 1+20*offset+overhead*(offset/self%capacity)
        n = size(labels)
        read(self%unit,pos=location,iostat=status) header,columns,positions,labels,values,marker
        call self%check(status,"Read sorted frame")
        groups = 1+count(labels(2:) /= labels(:n-1))
        if (any(header /= [int(self%block,int64),int(self%channel,int64),first,last,offset, &
            int(n,int64),groups,overhead+20_int64*n]) .or. marker /= trailer) call self%check(1,"Invalid frame metadata")
        if (any(labels <= 0) .or. any(positions <= 0) .or. any(.not. ieee_is_finite(values)) .or. &
            any(labels(2:) < labels(:n-1)) .or. &
            any(labels(2:) == labels(:n-1) .and. positions(2:) < positions(:n-1))) &
            call self%check(1,"Invalid frame payload")
    end subroutine

    subroutine finish(self,expected)
        class(sorted_runs), intent(inout) :: self
        integer(int64), intent(in) :: expected
        type(frame) :: input(2),output
        integer :: capacity,status,unit,i,side,n
        integer(int64) :: width,first,middle,last,offset,length,started
        logical :: left
        if (self%total /= expected .or. expected <= 0) call self%check(1,"Wrong number of contributions")
        call record_stage_seconds("sort_run_order",self%block,self%ordering%seconds,expected,self%channel,"disk")
        call record_stage_seconds("sort_run_frames",self%block,0.0_real64,self%ordering%calls,self%channel,"disk")
        capacity = self%capacity
        width = capacity
        if (expected > width) then
            do i = 1,2
                call allocate_frame(input(i))
            end do
            call allocate_frame(output)
        end if
        do
            flush(self%unit,iostat=status)
            call self%check(status,"Flush sorted runs")
            inquire(unit=self%unit,size=length,iostat=status)
            call self%check(status,"Measure sorted runs")
            if (length /= run_bytes(expected,capacity)) call self%check(1,"Wrong run length")
            if (width >= expected) exit
            started = stage_clock()
            call check_storage(self%path,length,1,self%block)
            call self%create(unit)
            do first = 0_int64,expected-1,2*width
                middle = min(expected,first+width)
                last = min(expected,first+2*width)
                input%index = capacity+1
                input(1)%cursor = first
                input(2)%cursor = middle
                n = 0
                do offset = first,last-1
                    call refill(input(1),first,middle)
                    call refill(input(2),middle,last)
                    left = input(2)%cursor == last
                    if (.not. left .and. input(1)%cursor < middle) then
                        left = input(1)%labels(input(1)%index) <= input(2)%labels(input(2)%index)
                    end if
                    side = merge(1,2,left)
                    n = n+1
                    associate(source=>input(side))
                        i = source%index
                        output%columns(n) = source%columns(i)
                        output%positions(n) = source%positions(i)
                        output%labels(n) = source%labels(i)
                        output%values(n) = source%values(i)
                        source%cursor = source%cursor+1
                        source%index = i+1
                    end associate
                    if (n == capacity .or. offset+1 == last) then
                        call self%write_frame(unit,first,last,offset+1-n,output%columns(:n),output%positions(:n), &
                            output%labels(:n),output%values(:n))
                        n = 0
                    end if
                end do
            end do
            call self%discard()
            self%unit = unit
            width = 2*width
            call record_stage("sort_merge_pass",self%block,started,expected,self%channel,"disk")
            call record_stage_seconds("sort_merge_bytes",self%block,0.0_real64,length,self%channel,"per_direction")
        end do
    contains
        subroutine allocate_frame(batch)
            type(frame), intent(out) :: batch
            allocate(batch%columns(capacity),batch%positions(capacity),batch%labels(capacity), &
                batch%values(capacity),stat=status)
            call self%check(status,"Allocate merge frame")
        end subroutine

        subroutine refill(batch,begin,limit)
            type(frame), intent(inout) :: batch
            integer(int64), intent(in) :: begin,limit
            integer :: length
            if (batch%cursor == limit) return
            if (batch%index <= capacity) return
            length = int(min(limit-batch%cursor,int(capacity,int64)))
            call self%read_frame(begin,limit,batch%cursor,batch%columns(:length),batch%positions(:length), &
                batch%labels(:length),batch%values(:length))
            batch%index = 1
        end subroutine
    end subroutine

    subroutine next(self,columns,positions,labels,values,n)
        class(sorted_runs), intent(inout) :: self
        integer, intent(out) :: columns(:),positions(:),labels(:),n
        real(real64), intent(out) :: values(:)
        integer(int64) :: started
        n = int(min(self%total-self%offset,int(self%capacity,int64)))
        if (n <= 0 .or. min(size(columns),size(positions),size(labels),size(values)) < n) &
            call self%check(1,"Invalid output frame")
        started = stage_clock()
        call self%read_frame(0_int64,self%total,self%offset,columns(:n),positions(:n),labels(:n),values(:n))
        self%offset = self%offset+n
        call self%readback%add(started)
        if (self%offset == self%total) then
            call self%discard()
            call record_stage_seconds("sort_scratch_readback",self%block,self%readback%seconds,self%total, &
                self%channel,"disk")
        end if
    end subroutine

    ! New CSF pairs reserve nondecreasing positions at append time. Stable label
    ! passes therefore preserve both position order and the original order of
    ! repeated contributions. For a single heap parent group the key is position.
    subroutine stable_group(columns,positions,labels,values)
        integer, intent(inout) :: columns(:),positions(:),labels(:)
        real(real64), intent(inout) :: values(:)
        integer, allocatable :: tmp_columns(:),tmp_positions(:),tmp_labels(:)
        real(real64), allocatable :: tmp_values(:)
        integer :: n,status,shift

        n = size(labels)
        if (n < 2) return
        allocate(tmp_columns(n),tmp_positions(n),tmp_labels(n),tmp_values(n),stat=status)
        if (status /= 0) call fail_file_io("Canonical grouping",status,"Cannot allocate channel workspace")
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
