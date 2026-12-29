! Sticky first error. Business code decides where to hand it to the serial/MPI handler.
module binary_stream_writer
    use, intrinsic :: iso_fortran_env, only: int8, int32, int64, real64
    use, intrinsic :: iso_c_binding, only: c_int8_t, c_ptr, c_size_t, c_null_char
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use binary_stream_codec, only: stream_error, set_stream_error, little_endian, supported_encoding, &
        checked_add, checked_align8, reverse_words
    use input_error_handling, only: track_staging, forget_staging
    use posix_services, only: stream_size_limit, stream_stored_size
    use binary_stream_publish, only: stream_publication
    implicit none (type, external)
    private
    public :: stream_writer, stream_error, require_stream

    ! Copy contiguous chunks into the byte buffer without allocating a
    ! TRANSFER result for each chunk. Strided actuals are packed per chunk.
    interface
        function copy_octets(destination,source,length) bind(c,name="memcpy") result(address)
            import c_int8_t, c_ptr, c_size_t
            implicit none (type, external)
            integer(c_int8_t), intent(out) :: destination(*)
            type(*), intent(in) :: source(*)
            integer(c_size_t), value :: length
            type(c_ptr) :: address
        end function
    end interface

    integer, parameter :: default_capacity = 1048576
    ! Optional timing at the actual Fortran stream calls. It does not imply device completion.
    type, public :: stream_write_metrics
        logical :: enabled=.false.
        integer(int64) :: calls=0,bytes=0,ticks=0,longest=0,flushes=0,flush_ticks=0
    end type
    type :: stream_writer
        private
        type(stream_error), public :: error
        type(stream_write_metrics), public :: metrics
        type(stream_publication) :: file
        integer(int8), allocatable :: buffer(:)
        integer :: used = 0, unit = -1
        integer(int64) :: cursor = 0, extent = 0, limit = 0
        logical :: borrowed = .false., named = .false.
    contains
        procedure :: open_staged
        procedure :: open_scratch
        procedure :: attach
        procedure :: tell
        procedure :: handle
        procedure :: staging_path
        procedure :: seek
        procedure :: write_at
        procedure :: flush_buffer
        procedure :: check_size
        procedure :: pad_align8
        procedure :: zeros
        procedure :: write_bytes
        procedure :: write_ascii
        procedure :: write_bool_i32
        procedure :: write_i32
        procedure :: write_i64
        procedure :: write_f64
        procedure :: write_i32_array
        procedure :: write_i64_array
        procedure :: write_f64_array
        generic :: append => write_bytes, write_ascii, write_bool_i32, write_i32, write_i64, write_f64, &
            write_i32_array, write_i64_array, write_f64_array
        procedure :: release_unit
        procedure :: seal
        procedure :: publish
        procedure :: finish_and_publish
        procedure :: seal_for_read
        procedure :: finish_for_read
        procedure :: abort
        procedure :: fail
        procedure, private :: initialize
        procedure, private :: drain
    end type
contains
    ! Explicit boundary for callers using the registered MPI/serial failure handler.
    subroutine require_stream(writer, context)
        use input_error_handling, only: fail_file_io
        type(stream_writer), intent(in) :: writer
        character(*), optional, intent(in) :: context
        character(:), allocatable :: operation
        if (writer%error%code == 0) return
        operation = writer%error%operation
        if (present(context)) operation = context//": "//operation
        call fail_file_io(operation,writer%error%code,writer%error%path//": "//writer%error%message)
    end subroutine

    subroutine initialize(self, path, capacity)
        class(stream_writer), intent(inout) :: self
        character(*), intent(in) :: path
        integer, optional, intent(in) :: capacity
        integer :: n, status
        character(512) :: message
        if (self%unit /= -1 .or. self%file%owned) then
            call self%fail("Open","Writer is still active")
            return
        end if
        self%error = stream_error()
        self%metrics = stream_write_metrics()
        self%file = stream_publication()
        self%file%path = path
        self%cursor = 0
        self%extent = 0
        self%limit = stream_size_limit()
        self%used = 0
        self%borrowed = .false.
        self%named = .false.
        n = default_capacity
        if (present(capacity)) n = capacity
        if (n < 8 .or. .not.supported_encoding()) then
            call self%fail("Initialize","Invalid buffer size or unsupported binary representation")
            return
        end if
        if (allocated(self%buffer)) then
            if (size(self%buffer) /= n) deallocate(self%buffer)
        end if
        if (.not.allocated(self%buffer)) then
            allocate(self%buffer(n),stat=status,errmsg=message)
            if (status /= 0) call self%fail("Allocate writer buffer",message,status)
        end if
    end subroutine

    subroutine open_staged(self,path,fixed_suffix,exclusive_target,sync_on_publish,capacity)
        class(stream_writer), intent(inout) :: self
        character(*), intent(in) :: path
        character(*), optional, intent(in) :: fixed_suffix
        logical, optional, intent(in) :: exclusive_target,sync_on_publish
        integer, optional, intent(in) :: capacity
        integer :: status
        call self%initialize(path,capacity)
        if (self%error%code /= 0) return
        call self%file%create(path,self%unit,self%error,fixed_suffix,exclusive_target,sync_on_publish)
        if (self%error%code /= 0) return
        call track_staging(self%unit,self%file%staging,status)
        if (status /= 0) call self%fail("Track staging","Cannot register private file",status)
    end subroutine

    subroutine open_scratch(self,capacity)
        class(stream_writer), intent(inout) :: self
        integer, optional, intent(in) :: capacity
        integer :: status
        character(512) :: message
        call self%initialize("scratch stream",capacity)
        if (self%error%code /= 0) return
        open(newunit=self%unit,status="scratch",access="stream",form="unformatted",action="readwrite", &
            iostat=status,iomsg=message)
        if (status /= 0) then
            self%unit = -1
            call self%fail("Open scratch stream",message,status)
        end if
    end subroutine

    ! Non-owning adapter for caller-managed I/O. Never close the caller's unit.
    subroutine attach(self,unit,capacity)
        class(stream_writer), intent(inout) :: self
        integer, intent(in) :: unit
        integer, optional, intent(in) :: capacity
        integer :: status
        integer(int64) :: pos,bytes
        character(512) :: message
        character(16) :: access_mode,form,action
        character(:), allocatable :: path
        logical :: opened
        call self%initialize("connected stream",capacity)
        if (self%error%code /= 0) return
        ! Save POS before flushing input. ifx otherwise reports a position
        ! relative to its discarded input buffer at the read/write boundary.
        inquire(unit=unit,opened=opened,named=self%named,access=access_mode,form=form,action=action, &
            pos=pos,size=self%extent,iostat=status,iomsg=message)
        if (status /= 0) then
            call self%fail("Inspect stream",message,status)
            return
        end if
        if (.not.opened) then
            call self%fail("Attach","Stream is not open")
            return
        end if
        if (access_mode /= "STREAM" .or. form /= "UNFORMATTED" .or. action == "READ") then
            call self%fail("Attach","Expected a writable unformatted stream")
            return
        end if
        ! Device files cannot support random-access backpatching. Some runtimes
        ! abort inside WRITE on these files before returning an IOSTAT.
        if (self%named) then
            allocate(character(1024) :: path)
            do
                inquire(unit=unit,name=path,iostat=status,iomsg=message)
                if (status /= 0) then
                    call self%fail("Identify borrowed stream",message,status)
                    return
                end if
                if (len_trim(path) < len(path)) exit
                path = path//path
            end do
            self%file%path = trim(path)
            status = stream_stored_size(self%file%path//c_null_char,bytes)
            if (status /= 0) then
                call self%fail("Attach","Expected an accessible regular file",status)
                return
            end if
        end if
        flush(unit,iostat=status,iomsg=message)
        if (status /= 0) then
            call self%fail("Flush borrowed stream",message,status)
            return
        end if
        self%unit = unit
        self%borrowed = .true.
        self%cursor = pos-1
    end subroutine

    integer(int64) function tell(self)
        class(stream_writer), intent(in) :: self
        tell = self%cursor
    end function

    integer function handle(self)
        class(stream_writer), intent(in) :: self
        handle = self%unit
    end function

    function staging_path(self) result(path)
        class(stream_writer), intent(in) :: self
        character(:), allocatable :: path
        path = ""
        if (allocated(self%file%staging)) path = self%file%staging
    end function

    subroutine fail(self,operation,message,status)
        class(stream_writer), intent(inout) :: self
        character(*), intent(in) :: operation,message
        integer, optional, intent(in) :: status
        if (.not.allocated(self%file%path)) self%file%path = "unopened stream"
        call set_stream_error(self%error,operation,self%file%path,message,status)
        call self%abort()
    end subroutine

    subroutine abort(self)
        class(stream_writer), intent(inout) :: self
        integer :: status
        character(512) :: message
        if (self%unit /= -1 .and. .not.self%borrowed) then
            if (self%file%owned) call forget_staging(self%unit)
            close(self%unit,iostat=status,iomsg=message)
            if (status /= 0) call set_stream_error(self%error,"Close",self%file%path,message,status)
        end if
        self%unit = -1
        self%used = 0
        call self%file%discard(self%error)
    end subroutine

    subroutine finish_write(metrics,started,n)
        type(stream_write_metrics), intent(inout) :: metrics
        integer(int64), intent(in) :: started
        integer, intent(in) :: n
        integer(int64) :: now
        call system_clock(now)
        metrics%calls=metrics%calls+1
        metrics%bytes=metrics%bytes+n
        metrics%ticks=metrics%ticks+(now-started)
        metrics%longest=max(metrics%longest,now-started)
    end subroutine

    ! Logical cursor includes buffered bytes. The underlying POS is never used
    ! to compute lengths after a read, a backpatch or a failed write.
    subroutine drain(self)
        class(stream_writer), intent(inout) :: self
        integer :: status
        integer(int64) :: started
        character(512) :: message
        if (self%error%code /= 0 .or. self%used == 0) return
        if (self%metrics%enabled) call system_clock(started)
        write(self%unit,pos=self%cursor-self%used+1,iostat=status,iomsg=message) self%buffer(:self%used)
        if (self%metrics%enabled) call finish_write(self%metrics,started,self%used)
        if (status /= 0) call self%fail("Write",message,status)
        self%used = 0
    end subroutine

    subroutine flush_buffer(self)
        class(stream_writer), intent(inout) :: self
        integer :: status
        integer(int64) :: started,now
        character(512) :: message
        call self%drain()
        if (self%error%code /= 0) return
        if (self%unit == -1) then
            call self%fail("Flush","Writer is not connected")
            return
        end if
        if (self%metrics%enabled) call system_clock(started)
        flush(self%unit,iostat=status,iomsg=message)
        if (self%metrics%enabled) then
            call system_clock(now)
            self%metrics%flushes=self%metrics%flushes+1
            self%metrics%flush_ticks=self%metrics%flush_ticks+(now-started)
        end if
        if (status /= 0) call self%fail("Flush",message,status)
    end subroutine

    subroutine check_size(self,expected)
        class(stream_writer), intent(inout) :: self
        integer(int64), optional, intent(in) :: expected
        integer(int64) :: bytes
        integer :: status
        integer(int8) :: last
        character(512) :: message
        character(:), allocatable :: path

        call self%flush_buffer()
        if (self%error%code /= 0) return
        inquire(unit=self%unit,size=bytes,iostat=status,iomsg=message)
        if (status /= 0) then
            call self%fail("Measure stream",message,status)
            return
        end if
        if (self%file%owned) then
            path = self%file%staging
        else if (self%named) then
            path = self%file%path
        end if
        if (allocated(path)) then
            status = stream_stored_size(trim(path)//c_null_char,bytes)
            if (status /= 0) then
                call self%fail("Measure stream","Cannot verify regular file "//trim(path),status)
                return
            end if
        else if (bytes > 0 .and. bytes == self%extent) then
            ! There is no directory entry to stat for a scratch stream.
            ! Force a read of its physical endpoint before passing it on.
            read(self%unit,pos=bytes,iostat=status,iomsg=message) last
            if (status == 0 .and. self%cursor /= bytes) read(self%unit,pos=self%cursor+1,iostat=status,iomsg=message)
            if (status /= 0) then
                call self%fail("Read scratch endpoint",message,status)
                return
            end if
        end if
        if (bytes /= self%extent) then
            write(message,'(a,i0,a,i0)') "Expected ",self%extent," bytes, found ",bytes
            call self%fail("Measure stream",message)
        else if (present(expected)) then
            if (bytes /= expected) call self%fail("Measure stream","Unexpected payload size")
        end if
    end subroutine

    subroutine seek(self,offset)
        class(stream_writer), intent(inout) :: self
        integer(int64), intent(in) :: offset
        if (self%error%code /= 0) return
        if (offset < 0 .or. offset >= huge(offset)) then
            call self%fail("Position","Invalid stream offset")
            return
        end if
        if (offset /= self%cursor) call self%drain()
        self%cursor = offset
    end subroutine

    subroutine write_at(self,offset,bytes)
        class(stream_writer), intent(inout) :: self
        integer(int64), intent(in) :: offset
        character(*), intent(in) :: bytes
        integer(int64) :: saved
        if (self%error%code /= 0) return
        if (offset < 0 .or. offset > self%extent-len(bytes,kind=int64)) then
            call self%fail("Backpatch","Field extends past stream")
            return
        end if
        saved = self%cursor
        call self%seek(offset)
        call self%write_ascii(bytes)
        call self%seek(saved)
    end subroutine

    subroutine write_bytes(self,bytes)
        class(stream_writer), intent(inout) :: self
        integer(int8), intent(in) :: bytes(:)
        integer(int64) :: total, first, next, started
        integer :: n, status
        character(512) :: message
        if (self%error%code /= 0) return
        total = size(bytes,kind=int64)
        next = checked_add(self%cursor,total)
        if (self%unit == -1 .or. next < 0 .or. next == huge(next)) then
            call self%fail("Write","Closed stream or byte offset overflow")
            return
        end if
        if (next > self%limit) then
            call self%fail("Write","Process file size limit exceeded")
            return
        end if
        first = 1
        do while (first <= total)
            if (self%used == 0 .and. total-first+1 >= size(self%buffer)) then
                n = int(min(total-first+1,1048576_int64))
                if (self%metrics%enabled) call system_clock(started)
                write(self%unit,pos=self%cursor+1,iostat=status,iomsg=message) bytes(first:first+n-1)
                if (self%metrics%enabled) call finish_write(self%metrics,started,n)
                if (status /= 0) then
                    call self%fail("Write bytes",message,status)
                    return
                end if
            else
                n = int(min(total-first+1,size(self%buffer,kind=int64)-self%used))
                self%buffer(self%used+1:self%used+n) = bytes(first:first+n-1)
                self%used = self%used+n
            end if
            first = first+n
            self%cursor = self%cursor+n
            if (self%used == size(self%buffer)) call self%drain()
            if (self%error%code /= 0) return
        end do
        self%extent = max(self%extent,next)
    end subroutine

    subroutine write_ascii(self,text)
        class(stream_writer), intent(inout) :: self
        character(*), intent(in) :: text
        integer(int64) :: start, last
        do start=1,len(text,kind=int64),65536
            last = min(start+65535,len(text,kind=int64))
            call self%write_bytes(transfer(text(start:last),[0_int8]))
            if (self%error%code /= 0) return
        end do
    end subroutine

    subroutine write_bool_i32(self,flag)
        class(stream_writer), intent(inout) :: self
        logical, intent(in) :: flag
        call self%write_i32(merge(1_int32,0_int32,flag))
    end subroutine

    subroutine zeros(self,count)
        class(stream_writer), intent(inout) :: self
        integer(int64), intent(in) :: count
        integer(int8), save :: zero(4096) = 0_int8
        integer(int64) :: remaining
        if (count < 0) call self%fail("Pad","Negative padding")
        remaining = count
        do while (remaining > 0)
            call self%write_bytes(zero(:min(remaining,size(zero,kind=int64))))
            if (self%error%code /= 0) return
            remaining = remaining-size(zero)
        end do
    end subroutine

    subroutine pad_align8(self)
        class(stream_writer), intent(inout) :: self
        call self%zeros(checked_align8(self%cursor)-self%cursor)
    end subroutine

    ! Most cache fields are scalars or short tuples. Pack these straight
    ! into the reusable buffer; avoid a heap temporary per orbital pair.
    integer function reserve(self,n) result(start)
        class(stream_writer), intent(inout) :: self
        integer, intent(in) :: n
        start = 0
        if (self%error%code /= 0) return
        if (self%unit == -1 .or. self%cursor >= huge(self%cursor)-n .or. self%cursor > self%limit-n) then
            call self%fail("Write field","Closed stream or file size limit exceeded")
            return
        end if
        if (size(self%buffer)-self%used < n) call self%drain()
        if (self%error%code /= 0) return
        start = self%used+1
        self%used = self%used+n
        self%cursor = self%cursor+n
        self%extent = max(self%extent,self%cursor)
    end function

    subroutine write_i32(self,value)
        class(stream_writer), intent(inout) :: self
        integer(int32), intent(in) :: value
        integer :: first
        if (self%error%code /= 0) return
        first = reserve(self,4)
        if (first == 0) return
        self%buffer(first:first+3) = transfer(value,[0_int8],4)
        if (.not.little_endian) self%buffer(first:first+3) = self%buffer(first+3:first:-1)
    end subroutine

    subroutine write_i32_array(self,values)
        class(stream_writer), intent(inout) :: self
        integer(int32), intent(in) :: values(:)
        integer(int64) :: first, last
        integer :: start, n, batch
        type(c_ptr) :: copied
        if (self%error%code /= 0) return
        if (self%unit == -1) then
            call self%fail("Write array","Closed stream")
            return
        end if
        batch = size(self%buffer)/4
        do first=1,size(values,kind=int64),batch
            last = min(first+batch-1,size(values,kind=int64))
            n = int(last-first+1)*4
            start = reserve(self,n)
            if (start == 0) return
            copied = copy_octets(self%buffer(start:),values(first:last),int(n,c_size_t))
            if (.not.little_endian) call reverse_words(self%buffer(start:start+n-1),4)
        end do
    end subroutine

    subroutine write_i64(self,value)
        class(stream_writer), intent(inout) :: self
        integer(int64), intent(in) :: value
        integer :: first
        if (self%error%code /= 0) return
        first = reserve(self,8)
        if (first == 0) return
        self%buffer(first:first+7) = transfer(value,[0_int8],8)
        if (.not.little_endian) self%buffer(first:first+7) = self%buffer(first+7:first:-1)
    end subroutine

    subroutine write_i64_array(self,values)
        class(stream_writer), intent(inout) :: self
        integer(int64), intent(in) :: values(:)
        integer(int64) :: first, last
        integer :: start, n, batch
        type(c_ptr) :: copied
        if (self%error%code /= 0) return
        if (self%unit == -1) then
            call self%fail("Write array","Closed stream")
            return
        end if
        batch = size(self%buffer)/8
        do first=1,size(values,kind=int64),batch
            last = min(first+batch-1,size(values,kind=int64))
            n = int(last-first+1)*8
            start = reserve(self,n)
            if (start == 0) return
            copied = copy_octets(self%buffer(start:),values(first:last),int(n,c_size_t))
            if (.not.little_endian) call reverse_words(self%buffer(start:start+n-1),8)
        end do
    end subroutine

    subroutine write_f64(self,value)
        class(stream_writer), intent(inout) :: self
        real(real64), intent(in) :: value
        integer :: first
        if (self%error%code /= 0) return
        if (.not.ieee_is_finite(value)) then
            call self%fail("Encode binary64","Non-finite value")
            return
        end if
        first = reserve(self,8)
        if (first == 0) return
        self%buffer(first:first+7) = transfer(value,[0_int8],8)
        if (.not.little_endian) self%buffer(first:first+7) = self%buffer(first+7:first:-1)
    end subroutine

    subroutine write_f64_array(self,values)
        class(stream_writer), intent(inout) :: self
        real(real64), intent(in) :: values(:)
        integer(int64) :: first, last
        integer :: start, n, batch
        type(c_ptr) :: copied
        if (self%error%code /= 0) return
        if (.not.all(ieee_is_finite(values))) then
            call self%fail("Encode binary64 array","Non-finite value")
            return
        end if
        if (self%unit == -1) then
            call self%fail("Write array","Closed stream")
            return
        end if
        batch = size(self%buffer)/8
        do first=1,size(values,kind=int64),batch
            last = min(first+batch-1,size(values,kind=int64))
            n = int(last-first+1)*8
            start = reserve(self,n)
            if (start == 0) return
            copied = copy_octets(self%buffer(start:),values(first:last),int(n,c_size_t))
            if (.not.little_endian) call reverse_words(self%buffer(start:start+n-1),8)
        end do
    end subroutine

    ! Transfer ownership of a scratch stream to its reader. An attached stream
    ! remains owned by its original caller. A staged file must first be sealed.
    subroutine release_unit(self,unit)
        class(stream_writer), intent(inout) :: self
        integer, optional, intent(out) :: unit
        if (present(unit)) unit = -1
        if (self%file%owned .or. (.not.present(unit) .and. .not.self%borrowed)) then
            call self%fail("Release","Cannot detach an owned file without a reader")
            return
        end if
        call self%check_size()
        if (self%error%code /= 0) return
        if (present(unit)) unit = self%unit
        self%unit = -1
    end subroutine

    subroutine seal(self)
        class(stream_writer), intent(inout) :: self
        integer :: status
        character(512) :: message
        if (self%error%code /= 0) return
        if (.not.self%file%owned) then
            call self%fail("Seal","Not a staged stream")
            return
        end if
        call self%flush_buffer()
        if (self%error%code /= 0) return
        call forget_staging(self%unit)
        close(self%unit,iostat=status,iomsg=message)
        self%unit = -1
        if (status /= 0) then
            call self%fail("Close staged stream",message,status)
            return
        end if
        call self%file%seal(self%extent,self%error)
        if (self%error%code /= 0) call self%abort()
    end subroutine

    subroutine publish(self)
        class(stream_writer), intent(inout) :: self
        if (self%error%code /= 0) return
        if (.not.self%file%sealed) then
            call self%fail("Publish","Unsealed stream")
            return
        end if
        call self%file%publish(self%error)
    end subroutine

    ! Open the sealed inode before renaming it. A concurrent replacement of
    ! the destination must not change the data consumed by this calculation.
    subroutine seal_for_read(self,unit)
        class(stream_writer), intent(inout) :: self
        integer, intent(out) :: unit
        integer :: status
        character(512) :: message
        unit = -1
        if (self%error%code /= 0) return
        if (.not.self%file%owned) then
            call self%release_unit(unit)
            return
        end if
        call self%seal()
        if (self%error%code /= 0) return
        open(newunit=unit,file=self%file%staging,status="old",action="read",access="stream",form="unformatted", &
            iostat=status,iomsg=message)
        if (status /= 0) then
            unit = -1
            call self%fail("Reopen staged stream",message,status)
            return
        end if
    end subroutine seal_for_read

    subroutine finish_for_read(self,unit)
        class(stream_writer), intent(inout) :: self
        integer, intent(out) :: unit
        integer :: status

        call self%seal_for_read(unit)
        if (self%error%code /= 0 .or. .not.self%file%owned) return
        call self%publish()
        if (self%error%code /= 0) then
            close(unit,iostat=status)
            unit = -1
        end if
    end subroutine

    subroutine finish_and_publish(self)
        class(stream_writer), intent(inout) :: self
        call self%seal()
        call self%publish()
    end subroutine
end module binary_stream_writer
