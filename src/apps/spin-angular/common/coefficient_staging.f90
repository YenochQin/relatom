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

    integer, parameter :: collecting = 1, sealed = 2, consumed = 3

    type, public :: staging_usage
        integer(int64) :: live=0, peak=0, pressure=0, failures=0
    end type

    type :: coefficient_channel
        integer :: rank, block_index, channel, capacity, state = collecting
        type(sorted_runs) :: runs
        procedure(growth_room), nopass, pointer :: sample_room => null()
        logical :: adaptive = .false., compacted = .false.
        character(20) :: growth_stop = "none"
        integer :: limit = 0, shared_ranks = 1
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
        procedure :: streamed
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
        if (buffer%block_index /= block_index .or. buffer%channel /= channel) &
            call buffer%fail("Restore",0,"Mismatched block or channel")
        source = buffer%storage()
        if (buffer%compacted .and. buffer%capacity == total .and. buffer%state == sealed .and. &
            buffer%appended == total .and. buffer%batches == 0) then
            call move_alloc(buffer%columns,columns)
            call move_alloc(buffer%positions,positions)
            call move_alloc(buffer%labels,labels)
            call move_alloc(buffer%values,values)
            buffer%state = consumed
        else
            allocate(columns(total),positions(total),labels(total),values(total),stat=status,errmsg=message)
            if (status /= 0) call fail_file_io("Allocate MCP sort arrays",status,message,block_index)
            call buffer%restore(columns,positions,labels,values)
        end if
        call record_stage("sort_scratch_readback",block_index,started,int(total,int64),channel,source)
    end subroutine

    subroutine initialize_channels(channels, prefix, rank, block_index, capacity, limit, adaptive, shared_ranks)
        type(coefficient_channel), intent(out) :: channels(31:)
        character(*), intent(in) :: prefix
        integer, intent(in) :: rank, block_index, capacity
        logical, optional, intent(in) :: adaptive
        integer, optional, intent(in) :: limit,shared_ranks
        integer :: channel
        character(2) :: suffix

        if (capacity <= 0 .or. capacity > 65536 .or. file_storage_size /= 8 .or. &
            storage_size(0) /= 32 .or. storage_size(0.0_real64) /= 64) &
            call fail_file_io("Initializing MCP batches", 0, "Invalid capacity or field widths", block_index)
        do channel = 31, ubound(channels,1)
            write(suffix,"(i2.2)") channel
            associate(buffer => channels(channel))
                ! Assign explicitly: AOCC can leave procedure components null
                ! on allocation of an array of channels with INTENT(OUT).
                buffer%sample_room => growth_room
                if (present(adaptive)) buffer%adaptive = adaptive
                if (present(shared_ranks)) buffer%shared_ranks = shared_ranks
                buffer%rank = rank
                buffer%block_index = block_index
                buffer%channel = channel
                buffer%capacity = capacity
                buffer%limit = capacity
                if (present(limit)) then
                    if (limit < capacity) call buffer%fail("Initialize",0,"Invalid sort limit")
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

    pure logical function streamed(self)
        class(coefficient_channel), intent(in) :: self
        streamed = self%batches > 0 .or. self%runs%retained > 0
    end function

    function storage(self) result(name)
        class(coefficient_channel), intent(in) :: self
        character(6) :: name
        name = merge("disk  ","memory",self%batches > 0)
        if (self%runs%retained > 0) name = merge("hybrid","slices",self%batches > 0)
    end function

    subroutine append(self, column, position, label, value)
        class(coefficient_channel), intent(inout) :: self
        integer, intent(in) :: column, position, label
        real(real64), intent(in) :: value
        integer :: n
        ! Keep block sums and stream offsets representable even at capacity one.
        if (self%state /= collecting .or. self%appended >= shiftr(huge(0_int64),7)) &
            call self%fail("Append",0,"Invalid state or channel overflow")
        if (position < self%previous_position) call self%fail("Append",0,"Decreasing CSF pair position")
        self%previous_position = position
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
        ! Retain the conservative growth check (new arrays plus three full
        ! frames) even when the later merge uses smaller windows.
        if (self%adaptive .and. used > 0) then
            room = self%sample_room(pressure=.true.,shared_ranks=self%shared_ranks)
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
            if (n == 1) call self%fail("Allocate",status,message)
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
        if (self%batches == 0) call self%runs%start(self%path,self%block_index,self%channel,self%capacity)
        call self%runs%append(self%columns(:n),self%positions(:n),self%labels(:n),self%values(:n))
        self%batches = self%batches + 1
        self%written = self%written + n
        self%pending = 0
    end subroutine

    subroutine seal_channels(channels,usage)
        type(coefficient_channel), intent(inout) :: channels(31:)
        type(staging_usage), optional, intent(in) :: usage
        type(staging_usage) :: stats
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
        stats = staging_usage(bytes,bytes+largest_old,count(channels%growth_stop == 'pressure',kind=int64), &
            count(channels%growth_stop == 'allocation_failed',kind=int64))
        if (present(usage)) stats = usage
        if (memory_report_mode() == 2) then
            write(error_unit,'(*(g0))') 'memory stage=sort_usage rank=',channels(31)%rank, &
                ' block=',channels(31)%block_index,' live_B=',stats%live,' resize_bound_B=',stats%peak, &
                ' spilled_channels=',count(channels%batches > 0),' batches=',sum(channels%batches), &
                ' pressure_stops=',stats%pressure,' allocation_failures=',stats%failures
        end if
        call record_stage("sort_live_bytes",channels(31)%block_index,stage_clock(),stats%live,storage="capacity")
        call record_stage("sort_resize_bound_bytes",channels(31)%block_index,stage_clock(), &
            stats%peak,storage=merge("pool_peak   ","old_plus_new",present(usage)))
        call record_stage("batch_seal",channels(31)%block_index,started,sum(channels%batches),storage="batches")
    end subroutine

    subroutine seal(self)
        class(coefficient_channel), intent(inout) :: self
        if (self%state /= collecting) call self%fail("Seal",0,"Invalid state")
        if (self%batches > 0) then
            if (self%pending > 0) call self%spill()
            if (allocated(self%columns)) deallocate(self%columns,self%positions,self%labels,self%values)
        end if
        self%state = sealed
    end subroutine

    subroutine merge_runs(self,block,channel,workspace,materialize)
        class(coefficient_channel), intent(inout) :: self
        integer, intent(in) :: block,channel
        integer(int64), optional, intent(in) :: workspace
        logical, optional, intent(in) :: materialize
        if (self%state /= sealed .or. self%appended /= self%written+self%runs%retained .or. &
            self%channel /= channel .or. self%block_index /= block .or. .not. self%streamed()) &
            call self%fail("Merge",0,"Invalid sorted channel")
        call self%runs%finish(self%appended,workspace,materialize)
        self%state = consumed
    end subroutine

    subroutine restore(self, columns, positions, labels, values)
        class(coefficient_channel), intent(inout) :: self
        integer, intent(out) :: columns(:), positions(:), labels(:)
        real(real64), intent(out) :: values(:)
        integer :: total
        if (self%streamed()) call self%fail("Restore",0,"Expected sorted merge")
        total = size(columns)
        if (self%state /= sealed .or. total /= self%appended .or. &
            any([size(positions),size(labels),size(values)] /= total)) call self%fail("Restore",0,"Count mismatch")
        if (total > 0) then
            columns = self%columns(:total)
            positions = self%positions(:total)
            labels = self%labels(:total)
            values = self%values(:total)
            deallocate(self%columns,self%positions,self%labels,self%values)
        end if
        self%state = consumed
    end subroutine
end module coefficient_staging
