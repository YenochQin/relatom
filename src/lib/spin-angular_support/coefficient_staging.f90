! One block-local, rank-private stream per overflowing integral channel.
module coefficient_staging
    use iso_fortran_env, only: int64, real64, file_storage_size, error_unit
    use memory_settings, only: memory_report_mode
    use input_error_handling, only: fail_file_io
    use angular_sort_budget, only: growth_room
    use angular_runs, only: sorted_runs
    use rangular_profile, only: stage_clock, record_stage
    implicit none (type, external)
    private
    public :: coefficient_channel, initialize_channels, seal_channels, load_sort_input

    character(*), parameter :: signature = "MCPB0001", terminator = "MCPB-END"
    integer, parameter :: collecting = 1, sealed = 2, consumed = 3

    type :: coefficient_channel
        integer :: unit = -1, rank, block_index, channel, capacity, state = collecting
        type(sorted_runs) :: runs
        procedure(growth_room), nopass, pointer :: sample_room => growth_room
        logical :: canonical = .false., adaptive = .false.
        character(20) :: growth_stop = "none"
        integer :: limit = 0
        integer :: pending = 0, previous_position = 0
        integer(int64) :: appended = 0, written = 0, batches = 0
        character(:), allocatable :: path
        integer, allocatable :: columns(:), positions(:), labels(:)
        real(real64), allocatable :: values(:)
    contains
        procedure :: append
        procedure :: restore
        procedure :: merge_runs
        procedure :: storage
        procedure, private :: spill
        procedure, private :: seal
        procedure, private :: fail
    end type
contains
    ! Restore the staged records for a single channel.
    subroutine load_sort_input(channel, block_index, total, columns, positions, labels, values, buffer)
        integer, intent(in) :: channel, block_index, total
        integer, allocatable, intent(out) :: columns(:), positions(:), labels(:)
        real(real64), allocatable, intent(out) :: values(:)
        type(coefficient_channel), intent(inout) :: buffer
        integer :: status
        character(256) :: message
        character(6) :: source
        integer(int64) :: started

        started = stage_clock()
        allocate(columns(total), positions(total), labels(total), values(total), stat=status, errmsg=message)
        if (status /= 0) call fail_file_io("Allocate MCP sort arrays",status,message,block_index)
        if (buffer%block_index /= block_index .or. buffer%channel /= channel) &
            call buffer%fail("Restore",0,"Mismatched block or channel")
        source = buffer%storage()
        call buffer%restore(columns,positions,labels,values)
        call record_stage("sort_scratch_readback",block_index,started,int(total,int64),channel,source)
    end subroutine

    subroutine initialize_channels(channels, prefix, rank, block_index, capacity, canonical, limit, adaptive)
        type(coefficient_channel), intent(out) :: channels(31:)
        character(*), intent(in) :: prefix
        integer, intent(in) :: rank, block_index, capacity
        logical, optional, intent(in) :: canonical, adaptive
        integer, optional, intent(in) :: limit
        integer :: channel
        character(2) :: suffix

        if (capacity <= 0 .or. capacity > 65536 .or. file_storage_size /= 8 .or. &
            storage_size(0) /= 32 .or. storage_size(0.0_real64) /= 64) &
            call fail_file_io("Initializing MCP batches", 0, "Invalid capacity or field widths", block_index)
        do channel = 31, ubound(channels,1)
            write(suffix,"(i2.2)") channel
            associate(buffer => channels(channel))
                if (present(canonical)) buffer%canonical = canonical
                if (present(adaptive)) buffer%adaptive = adaptive
                buffer%rank = rank
                buffer%block_index = block_index
                buffer%channel = channel
                buffer%capacity = capacity
                buffer%limit = capacity
                if (present(limit)) then
                    if (limit < capacity .or. .not. buffer%canonical) call buffer%fail("Initialize",0,"Invalid sort limit")
                    buffer%limit = limit
                end if
                buffer%path = trim(prefix)//".batch."//suffix
            end associate
        end do
    end subroutine

    subroutine fail(self, operation, status, message)
        class(coefficient_channel), intent(in) :: self
        character(*), intent(in) :: operation, message
        integer, intent(in) :: status
        character(192) :: context
        write(context,'(a,4(a,i0))') operation," rank=",self%rank," channel=",self%channel, &
            " appended=",self%appended," written=",self%written
        call fail_file_io(trim(context), status, message, self%block_index)
    end subroutine

    function storage(self) result(name)
        class(coefficient_channel), intent(in) :: self
        character(6) :: name
        name = merge("disk  ","memory",self%batches > 0)
    end function

    subroutine append(self, column, position, label, value)
        class(coefficient_channel), intent(inout) :: self
        integer, intent(in) :: column, position, label
        real(real64), intent(in) :: value
        integer :: n
        ! Keep block sums and stream offsets representable even at capacity one.
        if (self%state /= collecting .or. self%appended >= shiftr(huge(0_int64),7) .or. &
            (.not. self%canonical .and. self%appended >= huge(0)-1_int64)) &
            call self%fail("Append",0,"Invalid state or channel overflow")
        if (self%canonical) then
            if (position < self%previous_position) call self%fail("Append",0,"Decreasing CSF pair position")
            self%previous_position = position
        end if
        if (.not. allocated(self%columns)) call resize_batch(self,self%capacity)
        if (self%pending == self%capacity) then
            ! Once the first run is written its frame width must stay fixed.
            if (self%batches == 0 .and. self%capacity < self%limit) &
                call resize_batch(self,min(self%limit,2*self%capacity))
            if (self%pending == self%capacity) call self%spill()
        end if
        n = self%pending + 1
        self%columns(n) = column
        self%positions(n) = position
        self%labels(n) = label
        self%values(n) = value
        self%pending = n
        self%appended = self%appended + 1
    end subroutine

    subroutine resize_batch(self,requested)
        class(coefficient_channel), intent(inout) :: self
        integer, intent(in) :: requested
        integer :: n,status,used
        integer, allocatable :: columns(:),positions(:),labels(:)
        real(real64), allocatable :: values(:)
        character(256) :: message

        integer(int64) :: room

        n = requested
        used = self%pending
        ! The old arrays are still live. Allow for the new arrays and three
        ! future merge frames. Never renegotiate the grant inside a pair loop.
        if (self%adaptive .and. used > 0) then
            room = self%sample_room(pressure=.true.)
            if (room < 80_int64*n) then
                self%limit = used
                self%growth_stop = "pressure"
                call record_stage("sort_growth_stop",self%block_index,stage_clock(),int(used,int64),self%channel,"pressure")
                return
            end if
        end if
        do
            allocate(columns(n),positions(n),labels(n),values(n),stat=status,errmsg=message)
            if (status == 0) exit
            if (.not. self%canonical .or. n == 1) call self%fail("Allocate",status,message)
            if (allocated(columns)) deallocate(columns)
            if (allocated(positions)) deallocate(positions)
            if (allocated(labels)) deallocate(labels)
            if (allocated(values)) deallocate(values)
            if (used > 0) then
                self%limit = used
                self%growth_stop = "allocation_failed"
                call record_stage("sort_growth_stop",self%block_index,stage_clock(),int(used,int64), &
                    self%channel,"allocation_failed")
                return
            end if
            n = n/2
            self%limit = n
        end do
        if (used > 0) then
            columns(:used) = self%columns
            positions(:used) = self%positions
            labels(:used) = self%labels
            values(:used) = self%values
        end if
        call move_alloc(columns,self%columns)
        call move_alloc(positions,self%positions)
        call move_alloc(labels,self%labels)
        call move_alloc(values,self%values)
        self%capacity = n
    end subroutine

    subroutine spill(self)
        class(coefficient_channel), intent(inout) :: self
        integer :: n
        n = self%pending
        if (n < 1 .or. self%written+n /= self%appended) call self%fail("Spill",0,"Invalid pending count")
        if (self%canonical) then
            if (self%batches == 0) call self%runs%start(self%path,self%block_index,self%channel,self%capacity)
            call self%runs%append(self%columns(:n),self%positions(:n),self%labels(:n),self%values(:n))
        else
            call write_raw_batch(self,n)
        end if
        self%batches = self%batches + 1
        self%written = self%written + n
        self%pending = 0
    end subroutine

    subroutine write_raw_batch(self,n)
        class(coefficient_channel), intent(inout) :: self
        integer, intent(in) :: n
        integer :: status
        character(256) :: message
        if (self%batches == 0) then
            open(newunit=self%unit, file=self%path, status="new", form="unformatted", access="stream", &
                action="readwrite", iostat=status, iomsg=message)
            if (status /= 0) call self%fail("Open "//self%path,status,message)
            write(self%unit,iostat=status,iomsg=message) signature,self%block_index,self%channel,4,8,self%capacity
            if (status /= 0) call self%fail("Write header",status,message)
        end if
        write(self%unit,iostat=status,iomsg=message) self%batches+1,n,self%columns(:n),self%positions(:n), &
            self%labels(:n),self%values(:n)
        if (status /= 0) call self%fail("Write batch",status,message)
    end subroutine

    subroutine seal_channels(channels)
        type(coefficient_channel), intent(inout) :: channels(31:)
        integer :: channel
        integer(int64) :: started,bytes,largest_old
        started = stage_clock()
        bytes = 0
        largest_old = 0
        do channel = 31, ubound(channels,1)
            if (allocated(channels(channel)%labels)) then
                bytes = bytes+20_int64*size(channels(channel)%labels,kind=int64)
                largest_old = max(largest_old,20_int64*channels(channel)%capacity)
            end if
            call channels(channel)%seal()
        end do
        if (memory_report_mode() == 2) then
            write(error_unit,'(*(g0))') 'memory stage=sort_usage rank=',channels(31)%rank, &
                ' block=',channels(31)%block_index,' live_B=',bytes,' resize_bound_B=',bytes+largest_old, &
                ' spilled_channels=',count(channels%batches > 0),' batches=',sum(channels%batches), &
                ' pressure_stops=',count(channels%growth_stop == 'pressure'), &
                ' allocation_failures=',count(channels%growth_stop == 'allocation_failed')
        end if
        call record_stage("sort_live_bytes",channels(31)%block_index,stage_clock(),bytes,storage="capacity")
        call record_stage("sort_resize_bound_bytes",channels(31)%block_index,stage_clock(), &
            bytes+largest_old,storage="old_plus_new")
        call record_stage("batch_seal",channels(31)%block_index,started,sum(channels%batches),storage="batches")
    end subroutine

    subroutine seal(self)
        class(coefficient_channel), intent(inout) :: self
        integer :: status
        character(256) :: message
        if (self%state /= collecting) call self%fail("Seal",0,"Invalid state")
        if (self%batches > 0) then
            if (self%pending > 0) call self%spill()
            if (.not. self%canonical) then
                write(self%unit,iostat=status,iomsg=message) terminator,self%written,self%batches
                if (status /= 0) call self%fail("Write footer",status,message)
                flush(self%unit,iostat=status,iomsg=message)
                if (status /= 0) call self%fail("Flush",status,message)
            end if
            deallocate(self%columns,self%positions,self%labels,self%values)
        end if
        self%state = sealed
    end subroutine

    subroutine merge_runs(self,block,channel)
        class(coefficient_channel), intent(inout) :: self
        integer, intent(in) :: block,channel
        if (self%state /= sealed .or. self%appended /= self%written .or. self%channel /= channel .or. &
            self%block_index /= block .or. .not. self%canonical .or. self%batches < 1) &
            call self%fail("Merge",0,"Invalid sorted channel")
        call self%runs%finish(self%appended)
        self%state = consumed
    end subroutine

    subroutine restore(self, columns, positions, labels, values)
        class(coefficient_channel), intent(inout) :: self
        integer, intent(out) :: columns(:), positions(:), labels(:)
        real(real64), intent(out) :: values(:)
        integer :: n, first, last, status, header(5), total
        integer(int64) :: batch, sequence, count, batches, length, next_byte
        character(8) :: tag
        character(256) :: message
        if (self%canonical .and. self%batches > 0) call self%fail("Restore",0,"Expected sorted merge")
        total = size(columns)
        if (self%state /= sealed .or. total /= self%appended .or. &
            any([size(positions),size(labels),size(values)] /= total)) call self%fail("Restore",0,"Count mismatch")
        if (self%batches == 0) then
            if (total > 0) then
                columns = self%columns(:total)
                positions = self%positions(:total)
                labels = self%labels(:total)
                values = self%values(:total)
                deallocate(self%columns,self%positions,self%labels,self%values)
            end if
        else
            read(self%unit,pos=1,iostat=status,iomsg=message) tag,header
            if (status /= 0) call self%fail("Read header",status,message)
            if (tag /= signature .or. any(header /= [self%block_index,self%channel,4,8,self%capacity])) &
                call self%fail("Restore",0,"Invalid header")
            first = 1
            do batch = 1, self%batches
                read(self%unit,iostat=status,iomsg=message) sequence,n
                if (status /= 0) call self%fail("Read batch header",status,message)
                if (sequence /= batch .or. n /= min(self%capacity,total-first+1) .or. n < 1) &
                    call self%fail("Restore",0,"Invalid batch sequence or length")
                last = first-1+n
                read(self%unit,iostat=status,iomsg=message) columns(first:last),positions(first:last), &
                    labels(first:last),values(first:last)
                if (status /= 0) call self%fail("Read batch",status,message)
                first = last+1
            end do
            read(self%unit,iostat=status,iomsg=message) tag,count,batches
            if (status /= 0) call self%fail("Read footer",status,message)
            inquire(unit=self%unit,size=length,pos=next_byte,iostat=status,iomsg=message)
            if (status /= 0) call self%fail("Check length",status,message)
            if (tag /= terminator .or. count /= total .or. batches /= self%batches .or. &
                first-1 /= total .or. next_byte-1 /= length) call self%fail("Restore",0,"Invalid footer or length")
            close(self%unit,status="delete",iostat=status,iomsg=message)
            if (status /= 0) call self%fail("Close",status,message)
        end if
        self%state = consumed
    end subroutine
end module coefficient_staging
