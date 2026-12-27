! A rank-private, block-local page pool. Channels own FIFO chains; detached
! pages stay charged until reused or actually released. No MPI in this module.
module angular_page_pool
    use iso_fortran_env, only: int64,real64,error_unit
    use angular_sort_budget, only: sort_policy,sort_limits,auto_policy
    use angular_staging_config, only: batch_capacity
    use angular_runs, only: merge_bytes,radix_bytes,stable_group,packet=>resident_interval,interval_bytes,max_fan
    use coefficient_staging, only: coefficient_channel,seal_channels,staging_usage
    use memory_budget, only: mib,checked_add
    use memory_settings, only: memory_report_mode
    use input_error_handling, only: fail_file_io
    use rangular_profile, only: record_stage,stage_clock
    implicit none (type,external)
    private
    public :: page_pool

    type :: page
        integer, allocatable :: fields(:,:)
        real(real64), allocatable :: values(:)
        integer :: first=1,last=0
        type(page), pointer :: next=>null()
    end type
    type :: page_chain
        type(page), pointer :: head=>null(),tail=>null()
        integer(int64) :: count=0
    end type
    integer(int64), parameter :: page_header = storage_size(page(),kind=int64)/8
    integer(int64), parameter :: chain_bytes = storage_size(page_chain(),kind=int64)/8
    integer(int64), parameter :: growth_chunk = 64*mib

    type :: page_pool
        private
        type(page_chain), allocatable :: chain(:)
        type(page), pointer :: idle=>null()
        integer(int64), public :: page_bytes=0, reserve=0
        integer(int64) :: credit=0, resident_scratch=0
        integer(int64) :: pages=0, queued=0, peak_slots=0, peak_slack=0, copied=0
        integer(int64), public :: budget=0, live=0, peak=0, directory=0, largest_batch=0
        integer(int64), public :: drains=0, recycled=0, pressure_stops=0, allocation_failures=0
        integer, public :: page_size=0, batch_limit=0, first_victim=0
        logical :: frozen=.false., closed=.false.
    contains
        procedure :: start
        procedure :: append
        procedure :: freeze
        procedure :: seal
        procedure, private :: retain
        procedure, private :: acquire
        procedure, private :: drain
        procedure, private :: release_prefix
        procedure, private :: trim_idle
        procedure, private :: compact
        final :: destroy
    end type
contains
    subroutine start(self,channels,policy,limits,page_records,batch_mib)
        class(page_pool), intent(out) :: self
        type(coefficient_channel), intent(in) :: channels(31:)
        type(sort_policy), intent(in) :: policy
        type(sort_limits), intent(in) :: limits
        integer, optional, intent(in) :: page_records,batch_mib
        integer :: width,cap,status
        integer(int64) :: available,slots,metadata

        ! Report/fixed remain comparison paths. An emergency batch is not
        ! evidence of a reusable rank-wide grant.
        if (policy%mode /= auto_policy .or. limits%source == 'unknown_headroom') return
        self%budget = limits%applied
        if (policy%cap >= 0) self%budget = min(self%budget,policy%cap)
        metadata = size(channels,kind=int64)*chain_bytes
        available = self%budget-metadata-page_header-128-radix_bytes-merge_bytes(2,1)
        if (available < 60) return
        width = batch_capacity
        cap = 128
        if (present(page_records)) width = page_records
        if (present(batch_mib)) cap = batch_mib
        if (width < 1 .or. width > 65536 .or. cap < 1 .or. cap > 256) &
            call fail_file_io("Angular page pool",1,"Invalid page or batch limit")
        ! Bound the packing array and its stable radix copy together. Aim
        ! for at most 40% of a small grant; reserve at least one whole page.
        slots = min(cap*mib/20,max(1_int64,available/100))
        self%page_size = int(min(int(width,int64),slots))
        self%batch_limit = int(slots-mod(slots,int(self%page_size,int64)))
        self%page_bytes = page_header+20_int64*self%page_size
        self%reserve = 128+max(merge_bytes(2,1),radix_bytes+40_int64*self%batch_limit)
        allocate(self%chain(31:ubound(channels,1)),stat=status)
        if (status /= 0) call fail_file_io("Angular page pool",status,"Allocate channel queues")
        self%live = metadata
        self%peak = metadata
    end subroutine

    subroutine append(self,channels,channel,column,position,label,value)
        class(page_pool), intent(inout) :: self
        type(coefficient_channel), intent(inout) :: channels(31:)
        integer, intent(in) :: channel,column,position,label
        real(real64), intent(in) :: value
        integer :: i
        logical :: need
        if (self%frozen) call fail_file_io("Angular page pool",1,"Append after freeze")
        if (.not. allocated(self%chain)) then
            call channels(channel)%append(column,position,label,value)
            return
        end if
        if (position < channels(channel)%previous_position .or. &
            channels(channel)%appended >= shiftr(huge(0_int64),7)) &
            call fail_file_io("Angular page pool",1,"Invalid position or contribution count",channels(channel)%block_index)
        need = .not. associated(self%chain(channel)%tail)
        if (.not. need) need = self%chain(channel)%tail%last == self%page_size
        if (need) call self%acquire(channels,channel)
        associate(q=>self%chain(channel),ch=>channels(channel))
            i = q%tail%last+1
            q%tail%fields(i,1) = column
            q%tail%fields(i,2) = position
            q%tail%fields(i,3) = label
            q%tail%values(i) = value
            q%tail%last = i
            q%count = q%count+1
            self%queued = self%queued+1
            ch%previous_position = position
            ch%appended = ch%appended+1
        end associate
    end subroutine

    subroutine acquire(self,channels,channel)
        class(page_pool), intent(inout) :: self
        type(coefficient_channel), intent(inout) :: channels(31:)
        integer, intent(in) :: channel
        type(page), pointer :: node
        integer :: i,victim,status
        integer(int64) :: room
        logical :: grow,pressure
        nullify(node)
        pressure = .false.
        grow = .not. associated(self%idle) .and. self%page_bytes <= self%budget-self%live-self%reserve
        if (grow .and. channels(channel)%adaptive .and. self%credit < self%page_bytes) then
            ! A local check can only tighten the block grant. Avoid a procfs
            ! walk per small page, and do not count idle pages as free memory.
            room = channels(channel)%sample_room(pressure=.true.,shared_ranks=channels(channel)%shared_ranks)
            self%credit = min(growth_chunk,max(0_int64,room-self%reserve))
            if (self%credit < self%page_bytes .and. self%live > size(channels,kind=int64)*chain_bytes) then
                pressure = .true.
                grow = .false.
                self%pressure_stops = self%pressure_stops+1
            end if
        end if
        if (grow) then
            do
                allocate(node,stat=status)
                if (status == 0) then
                    allocate(node%fields(self%page_size,3),node%values(self%page_size),stat=status)
                    if (status /= 0) deallocate(node)
                end if
                if (status == 0) exit
                nullify(node)
                self%allocation_failures = self%allocation_failures+1
                ! Before the first successful allocation no chain depends
                ! on the page width. Thereafter the block uses one width.
                if (self%pages > 0 .or. self%page_size == 1) exit
                self%page_size = self%page_size/2
                self%page_bytes = page_header+20_int64*self%page_size
                self%batch_limit = self%batch_limit-mod(self%batch_limit,self%page_size)
            end do
            if (status == 0) then
                self%pages = self%pages+1
                self%peak_slots = max(self%peak_slots,self%pages*self%page_size)
                self%live = self%live+self%page_bytes
                self%peak = max(self%peak,self%live)
                self%credit = max(0_int64,self%credit-self%page_bytes)
            else
                pressure = .true.
            end if
        end if
        if (.not. associated(node)) then
            do while (.not. associated(self%idle))
                victim = 31
                do i = 32,ubound(channels,1)
                    if (self%chain(i)%count > self%chain(victim)%count) victim = i
                end do
                if (self%chain(victim)%count == 0) &
                    call fail_file_io("Angular page pool",1,"Cannot acquire minimum page",channels(channel)%block_index)
                if (self%first_victim == 0) self%first_victim = victim
                ! Plan 0024 [pool-spill] The pair loop cannot resume until a drain returns a reusable page.
                call self%drain(channels(victim),pressure)
            end do
            node => self%idle
            self%idle => node%next
            self%recycled = self%recycled+1
        end if
        self%peak_slack = max(self%peak_slack,self%pages*self%page_size-self%queued-1)
        nullify(node%next)
        node%first = 1
        node%last = 0
        associate(q=>self%chain(channel))
            if (associated(q%tail)) then
                q%tail%next => node
            else
                q%head => node
            end if
            q%tail => node
        end associate
    end subroutine

    ! Read a prefix without unlinking it. Failed allocations and short
    ! writes cannot expose a partly consumed queue to the next operation.
    subroutine pack_prefix(q,n,batch,status)
        type(page_chain), intent(in) :: q
        integer, intent(in) :: n
        type(packet), intent(out) :: batch
        integer, intent(out) :: status
        type(page), pointer :: node
        integer :: done,m,first,last
        allocate(batch%columns(n),batch%positions(n),batch%labels(n),batch%values(n),stat=status)
        if (status /= 0) return
        node => q%head
        done = 0
        do while (done < n)
            if (.not. associated(node)) call fail_file_io("Angular page pool",1,"Short page chain")
            first = node%first
            m = min(n-done,node%last-first+1)
            last = first+m-1
            batch%columns(done+1:done+m) = node%fields(first:last,1)
            batch%positions(done+1:done+m) = node%fields(first:last,2)
            batch%labels(done+1:done+m) = node%fields(first:last,3)
            batch%values(done+1:done+m) = node%values(first:last)
            done = done+m
            node => node%next
        end do
    end subroutine

    subroutine release_prefix(self,channel,n)
        class(page_pool), intent(inout) :: self
        integer, intent(in) :: channel,n
        integer :: left,m
        type(page), pointer :: node
        associate(q=>self%chain(channel))
            left = n
            do while (left > 0)
                node => q%head
                m = min(left,node%last-node%first+1)
                node%first = node%first+m
                left = left-m
                if (node%first > node%last) then
                    q%head => node%next
                    if (.not. associated(q%head)) nullify(q%tail)
                    node%next => self%idle
                    self%idle => node
                end if
            end do
            q%count = q%count-n
            self%queued = self%queued-n
        end associate
    end subroutine

    subroutine trim_idle(self)
        class(page_pool), intent(inout) :: self
        type(page), pointer :: node
        do while (associated(self%idle))
            node => self%idle
            self%idle => node%next
            deallocate(node)
            self%live = self%live-self%page_bytes
            self%pages = self%pages-1
        end do
    end subroutine

    subroutine destroy(self)
        type(page_pool), intent(inout) :: self
        integer :: i
        if (allocated(self%chain)) then
            do i = lbound(self%chain,1),ubound(self%chain,1)
                associate(q=>self%chain(i))
                    if (associated(q%tail)) then
                        q%tail%next => self%idle
                        self%idle => q%head
                    end if
                end associate
            end do
        end if
        call self%trim_idle()
    end subroutine

    subroutine reserve_disk_frame(self,ch)
        class(page_pool), intent(inout) :: self
        type(coefficient_channel), intent(inout) :: ch
        integer(int64) :: old,extra,available
        logical :: ok
        if (ch%batches == 0) call ch%runs%start(ch%path,ch%block_index,ch%channel,1,variable=.true.)
        old = ch%runs%directory_bytes()
        extra = ch%runs%directory_request()
        available = self%budget-self%live-max(self%resident_scratch,merge_bytes(2,1),radix_bytes+40)
        call ch%runs%reserve_frame(available,ok)
        if (.not. ok) then
            write(error_unit,'(*(g0))') "Angular frame directory rank=",ch%rank," channel=",ch%channel, &
                " entries=",ch%batches," requested_B=",extra," available_B=",available
            call fail_file_io("Angular page pool",1,"Cannot reserve frame directory",ch%block_index)
        end if
        self%peak = max(self%peak,self%live+extra)
        extra = ch%runs%directory_bytes()-old
        self%directory = self%directory+extra
        self%live = self%live+extra
    end subroutine

    subroutine drain(self,ch,pressure)
        class(page_pool), intent(inout) :: self
        type(coefficient_channel), intent(inout) :: ch
        logical, intent(in) :: pressure
        type(packet) :: batch
        integer(int64) :: available,room,started
        integer :: n,status
        started = stage_clock()
        call reserve_disk_frame(self,ch)
        available = self%budget-self%live-radix_bytes
        if (ch%adaptive .and. .not. pressure) then
            room = ch%sample_room(pressure=.true.,shared_ranks=ch%shared_ranks)
            ! One page of packing and scratch was reserved on acquisition.
            ! Recheck before taking a larger batch, including at block seal.
            room = max(40_int64*self%page_size,room-radix_bytes)
            if (room < min(available,40_int64*self%batch_limit) .and. &
                room/40 < self%chain(ch%channel)%count) self%pressure_stops = self%pressure_stops+1
            available = min(available,room)
        end if
        n = int(min(self%chain(ch%channel)%count,int(self%batch_limit,int64),available/40))
        if (pressure) n = min(n,self%page_size)
        if (n < 1) call fail_file_io("Angular page pool",1,"Insufficient sorting workspace",ch%block_index)
        do
            self%peak = max(self%peak,self%live+40_int64*n+radix_bytes)
            call pack_prefix(self%chain(ch%channel),n,batch,status)
            if (status == 0) then
                self%copied = checked_add(self%copied,20_int64*n)
                call ch%runs%append(batch%columns,batch%positions,batch%labels,batch%values,status)
            end if
            if (status == 0) exit
            self%allocation_failures = self%allocation_failures+1
            if (n == 1) call fail_file_io("Angular page pool",status,"Cannot sort one record",ch%block_index)
            n = n/2
        end do
        call self%release_prefix(ch%channel,n)
        ch%written = ch%written+n
        ch%batches = ch%batches+1
        ch%capacity = ch%runs%capacity
        self%largest_batch = max(self%largest_batch,int(n,int64))
        self%drains = self%drains+1
        ! Plan 0024 [pool-spill] Completion of packing, sorting, stream write and page return.
        ! Both acquire and seal use this path. The CSV row does not imply device writeback has finished.
        call record_stage("sort_pool_batch",ch%block_index,started,int(n,int64),ch%channel,"disk")
    end subroutine

    ! A wholly resident channel needs one exact contiguous copy. Once the
    ! pages are returned, that same allowance covers its later radix scratch.
    subroutine compact(self,ch,success)
        class(page_pool), intent(inout) :: self
        type(coefficient_channel), intent(inout) :: ch
        logical, intent(out) :: success
        type(packet) :: batch
        integer(int64) :: bytes,room
        integer :: n,status

        success = .false.
        if (ch%appended >= huge(0)) return
        n = int(ch%appended)
        bytes = 20_int64*n
        if (bytes+radix_bytes > self%budget-self%live) return
        if (ch%adaptive .and. bytes > mib) then
            room = ch%sample_room(pressure=.true.,shared_ranks=ch%shared_ranks)
            if (room < bytes) then
                self%pressure_stops = self%pressure_stops+1
                return
            end if
        end if
        call pack_prefix(self%chain(ch%channel),n,batch,status)
        if (status /= 0) then
            self%allocation_failures = self%allocation_failures+1
            return
        end if
        call move_alloc(batch%columns,ch%columns)
        call move_alloc(batch%positions,ch%positions)
        call move_alloc(batch%labels,ch%labels)
        call move_alloc(batch%values,ch%values)
        self%live = self%live+bytes
        self%peak = max(self%peak,self%live)
        self%resident_scratch = max(self%resident_scratch,bytes+radix_bytes)
        self%copied = checked_add(self%copied,bytes)
        ch%compacted = .true.
        call self%release_prefix(ch%channel,n)
        call self%trim_idle()
        ch%capacity = n
        ch%pending = n
        success = .true.
    end subroutine

    ! No CSF or kernel state is needed beyond this point. Account for
    ! every prefix and suffix separately while the page chains still exist.
    subroutine freeze(self,channels)
        class(page_pool), intent(inout) :: self
        type(coefficient_channel), intent(in) :: channels(31:)
        type(page), pointer :: node
        integer(int64) :: tail,idle,queued
        integer :: i
        logical :: detail
        if (self%frozen) call fail_file_io("Angular page pool",1,"Repeated freeze")
        self%frozen = .true.
        detail = memory_report_mode() == 2
        queued = 0
        do i = 31,ubound(channels,1)
            associate(ch=>channels(i))
                tail = ch%pending
                if (allocated(self%chain)) tail = self%chain(i)%count
                if (tail < 0 .or. ch%written+tail /= ch%appended .or. ch%written /= ch%runs%total .or. &
                    ch%batches /= ch%runs%frame_count) call fail_file_io("Angular page pool",1,"Invalid prefix",ch%block_index)
                queued = checked_add(queued,tail)
                if (detail) write(error_unit,'(*(g0))') 'memory stage=sort_freeze rank=',ch%rank,' block=',ch%block_index, &
                    ' channel=',i,' batches=',ch%batches,' prefix_B=',20*ch%written,' tail_B=',20*tail, &
                    ' stream_B=',ch%runs%stream_bytes(),' last_position=',ch%previous_position
            end associate
        end do
        if (.not. allocated(self%chain)) return
        if (queued < 0 .or. queued /= self%queued) call fail_file_io("Angular page pool",1,"Invalid frozen count")
        if (.not. detail) return
        idle = 0
        node => self%idle
        do while (associated(node))
            idle = idle+1
            node => node%next
        end do
        write(error_unit,'(*(g0))') 'memory stage=sort_pages rank=',channels(31)%rank,' block=',channels(31)%block_index, &
            ' active_B=',(self%pages-idle)*self%page_bytes,' idle_B=',idle*self%page_bytes,' payload_B=',20*queued, &
            ' directory_B=',self%directory,' live_B=',self%live,' budget_B=',self%budget,' reserve_B=',self%reserve
    end subroutine

    ! Pack at most one controlled batch at a time. Release its pages only
    ! after sorting succeeded. The original grant covers all later channels,
    ! descriptor arrays, the transient copy, and the largest final cursor set.
    subroutine retain(self,ch,success)
        class(page_pool), intent(inout) :: self
        type(coefficient_channel), intent(inout) :: ch
        logical, intent(out) :: success
        type(packet), allocatable :: parts(:)
        integer(int64) :: records,lanes,bytes,room,first,started,minimum,available
        integer :: width,n,i,j,status

        success = .false.
        records = self%chain(ch%channel)%count
        if (records <= 0 .or. ch%batches >= max_fan) return
        available = self%budget-self%live
        ! Leave space for interval descriptors. Page-aligned batches release
        ! at least the bytes transferred, including a partially drained head.
        width = int(min(int(self%batch_limit,int64),records))
        do
            lanes = 1+(records-1)/width
            if (lanes+ch%batches > max_fan) return
            bytes = lanes*interval_bytes
            minimum = max(self%resident_scratch,merge_bytes(int(ch%batches+lanes),1))
            if (bytes+minimum > available) return
            if (bytes+radix_bytes+40_int64*width <= available) exit
            width = int((available-bytes-radix_bytes)/40)
            if (width < self%page_size) return
            width = width-mod(width,self%page_size)
        end do
        started = stage_clock()
        allocate(parts(lanes),stat=status)
        if (status /= 0) then
            self%allocation_failures = self%allocation_failures+1
            return
        end if
        self%live = self%live+bytes
        self%peak = max(self%peak,self%live)
        first = ch%written
        do i = 1,size(parts)
            n = int(min(int(width,int64),self%chain(ch%channel)%count))
            if (ch%adaptive) then
                room = ch%sample_room(pressure=.true.,shared_ranks=ch%shared_ranks)
                if (room < max(40_int64*n+radix_bytes,minimum)) then
                    self%pressure_stops = self%pressure_stops+1
                    exit
                end if
            end if
            self%peak = max(self%peak,self%live+40_int64*n+radix_bytes)
            associate(part=>parts(i))
                call pack_prefix(self%chain(ch%channel),n,part,status)
                if (status == 0) then
                    self%copied = checked_add(self%copied,20_int64*n)
                    call stable_group(part%columns,part%positions,part%labels,part%values,status)
                end if
                if (status /= 0) then
                    self%allocation_failures = self%allocation_failures+1
                    part = packet()
                    exit
                end if
                part%first = first
                first = first+n
            end associate
            self%live = self%live+20_int64*n
            call self%release_prefix(ch%channel,n)
            call self%trim_idle()
        end do
        if (i <= size(parts)) then
            ! Nothing has reached the formal writer. Flush only the sorted
            ! prefix in source order, then drain the untouched page suffix.
            do j = 1,i-1
                associate(part=>parts(j))
                    n = size(part%labels)
                    call reserve_disk_frame(self,ch)
                    call ch%runs%write_sorted(part%columns,part%positions,part%labels,part%values)
                    part = packet()
                end associate
                self%live = self%live-20_int64*n
                self%largest_batch = max(self%largest_batch,int(n,int64))
                self%drains = self%drains+1
                ch%written = ch%written+n
                ch%batches = ch%batches+1
                ch%capacity = ch%runs%capacity
                ! Plan 0024 [pool-spill] Only a failed hybrid retention attempt writes this sorted prefix.
                call record_stage("sort_pool_batch",ch%block_index,started,int(n,int64),ch%channel,"fallback")
                started = stage_clock()
            end do
            self%live = self%live-bytes
            return
        end if
        if (ch%batches == 0) call ch%runs%start(ch%path,ch%block_index,ch%channel,width,variable=.true.,resident_only=.true.)
        call move_alloc(parts,ch%runs%tail)
        ch%runs%retained = records
        self%resident_scratch = minimum
        success = .true.
        call record_stage("sort_pool_retained",ch%block_index,started,records,ch%channel,ch%storage())
    end subroutine

    subroutine seal(self,channels,hybrid)
        class(page_pool), intent(inout) :: self
        type(coefficient_channel), intent(inout) :: channels(31:)
        logical, optional, intent(in) :: hybrid
        integer :: i,phase
        integer(int64) :: started,preseal
        logical :: resident,candidate
        if (self%closed) call fail_file_io("Angular page pool",1,"Repeated seal")
        if (.not. self%frozen) call self%freeze(channels)
        self%closed = .true.
        candidate = .false.
        if (present(hybrid)) candidate = hybrid
        if (allocated(self%chain)) then
            started = stage_clock()
            preseal = self%live
            call self%trim_idle()
            ! Tails with a disk prefix go first. In the experiment, their
            ! sorted intervals remain charged while processing earlier
            ! resident channels; the control drains them as before.
            do phase = 1,2
                do i = 31,ubound(channels,1)
                    if (self%chain(i)%count == 0) cycle
                    if (phase == 1 .and. channels(i)%batches == 0) cycle
                    if (candidate .and. (channels(i)%batches > 0 .or. self%chain(i)%count > self%batch_limit)) then
                        call self%retain(channels(i),resident)
                        if (resident) cycle
                    end if
                    if (channels(i)%batches == 0) then
                        call self%compact(channels(i),resident)
                        if (resident) cycle
                    end if
                    do while (self%chain(i)%count > 0)
                        ! Plan 0024 [pool-spill] Drain the unretained suffix after traversal has ended.
                        call self%drain(channels(i),.false.)
                        call self%trim_idle()
                    end do
                end do
            end do
            self%live = self%live-size(self%chain,kind=int64)*chain_bytes
            deallocate(self%chain)
            if (self%pages /= 0 .or. self%queued /= 0 .or. self%copied < 0) &
                call fail_file_io("Angular page pool",1,"Invalid page accounting",channels(31)%block_index)
            if (self%peak > self%budget .or. self%live+self%resident_scratch > self%budget) &
                call fail_file_io("Angular page pool",1,"Exceeded block grant",channels(31)%block_index)
            do i = 31,ubound(channels,1)
                associate(ch=>channels(i))
                    if (ch%written+ch%pending+ch%runs%retained /= ch%appended .or. &
                        ch%batches /= ch%runs%frame_count) &
                        call fail_file_io("Angular page pool",1,"Incomplete channel",ch%block_index)
                end associate
            end do
            if (memory_report_mode() == 2) then
                write(error_unit,'(*(g0))') 'memory stage=sort_pool rank=',channels(31)%rank, &
                    ' block=',channels(31)%block_index,' budget_B=',self%budget,' peak_B=',self%peak, &
                    ' live_B=',self%live,' directory_B=',self%directory,' page_B=',self%page_bytes, &
                    ' batch_limit_B=',20_int64*self%batch_limit,' largest_batch_B=',20*self%largest_batch, &
                    ' page_capacity_B=',20*self%peak_slots,' unused_peak_B=',20*self%peak_slack,' packed_B=',self%copied, &
                    ' batches=',self%drains,' pressure_stops=',self%pressure_stops, &
                    ' allocation_failures=',self%allocation_failures
            end if
            call record_stage("sort_pool_grant_bytes",channels(31)%block_index,stage_clock(),self%budget,storage="pool")
            call record_stage("sort_pool_peak_bytes",channels(31)%block_index,started,self%peak,storage="pool")
            call seal_channels(channels,staging_usage(preseal,self%peak,self%pressure_stops,self%allocation_failures))
        else
            call seal_channels(channels)
        end if
    end subroutine
end module angular_page_pool
