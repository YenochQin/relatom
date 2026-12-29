! Bounded, pair-aligned staging for one ordered transition block pair.
module transition_pair_staging
    use iso_fortran_env, only: int32, int64, real64
    use binary_stream_writer, only: stream_writer, require_stream
    implicit none (type, external)
    private
    public :: transition_batch_capacity, pair_buffer, spill_buffer_bytes

    ! One single-term record occupies six 32-bit words. Keep complete pairs
    ! in the tail, without padding between the labels and binary64 weights.
    integer, parameter :: words_per_slot = 6, spill_buffer_bytes = 16384
    type :: pair_buffer
        private
        integer(int32), allocatable :: words(:)
        integer :: capacity = 0, used = 0, consumed = 0
        integer(int64) :: on_disk = 0, disk_bytes = 0
    contains
        procedure :: initialize
        procedure :: append_pair
        procedure :: start_replay
        procedure :: read_pair
        procedure :: finish_replay
    end type
contains
    integer function transition_batch_capacity() result(slots)
        use input_error_handling, only: fail_file_io
        character(32) :: value
        integer :: status

        slots = 8192
        call get_environment_variable("RELATOM_TRANSITION_BATCH",value,status=status)
        if (status == 1) return
        if (status == 0 .and. len_trim(value) > 0 .and. verify(trim(value),"0123456789") == 0) then
            read(value,*,iostat=status) slots
            if (status == 0) then
                if (slots >= 0 .and. int(slots,int64)*words_per_slot <= huge(0)) return
            end if
        end if
        call fail_file_io("RELATOM_TRANSITION_BATCH",1,"Expected a nonnegative transition batch capacity")
    end function

    subroutine initialize(self,slots,output)
        class(pair_buffer), intent(out) :: self
        integer, intent(in) :: slots
        type(stream_writer), intent(inout) :: output

        if (slots < 0 .or. int(slots,int64)*words_per_slot > huge(0)) then
            call output%fail("Initialize transition staging","Invalid batch capacity")
            call require_stream(output)
        end if
        self%capacity = slots*words_per_slot
    end subroutine

    subroutine append_pair(self,scratch,pair,bra,ket,labels,coefficients)
        class(pair_buffer), intent(inout) :: self
        type(stream_writer), intent(inout) :: scratch
        integer(int64), intent(in) :: pair
        integer, intent(in) :: bra,ket,labels(:)
        real(real64), intent(in) :: coefficients(:)
        integer :: n, needed, first, j, status

        n = size(labels)
        needed = 3*(1+n)
        if (.not.allocated(self%words) .and. needed <= self%capacity) then
            allocate(self%words(self%capacity),stat=status)
            ! A resident tail is optional. Fall back to the direct spill path.
            if (status /= 0) self%capacity = 0
        end if
        if (needed > self%capacity-self%used) then
            if (scratch%handle() == -1) call scratch%open_scratch(capacity=spill_buffer_bytes)
            if (scratch%error%code /= 0) return
            if (self%used > 0) then
                call scratch%append(self%words(:self%used))
                if (scratch%error%code /= 0) return
                self%used = 0
                self%on_disk = pair-1
            end if
            ! Never split a pair or expand the batch for a large diagonal record.
            if (needed > self%capacity) then
                call scratch%append([bra,ket,n])
                call scratch%append(labels)
                call scratch%append(coefficients)
                self%on_disk = pair
                return
            end if
        end if

        first = self%used + 1
        self%words(first:first+2) = [bra,ket,n]
        self%words(first+3:first+2+n) = labels
        first = first+3+n
        do j=1,n
            self%words(first:first+1) = transfer(coefficients(j),[0_int32],2)
            first = first+2
        end do
        self%used = self%used + needed
    end subroutine

    subroutine start_replay(self,unit,expected_bytes,output)
        use binary_stream_codec, only: check_native_input
        class(pair_buffer), intent(inout) :: self
        integer, intent(in) :: unit
        integer(int64), intent(in) :: expected_bytes
        type(stream_writer), intent(inout) :: output
        integer :: status

        if ((self%on_disk > 0) .neqv. (unit /= -1)) then
            call output%fail("Replay transition pairs","Missing or unexpected scratch stream")
            call require_stream(output)
        end if
        if (unit /= -1) then
            inquire(unit=unit,size=self%disk_bytes,iostat=status)
            if (status /= 0) call output%fail("Measure transition scratch","Cannot measure scratch stream",status)
            call require_stream(output)
            call check_native_input(unit,output%error)
            if (output%error%code /= 0) call output%abort()
            call require_stream(output)
        end if
        if (self%disk_bytes /= expected_bytes-4_int64*int(self%used,int64)) &
            call output%fail("Replay transition pairs","Inconsistent scratch length")
        call require_stream(output)
    end subroutine

    subroutine read_pair(self,unit,output,pair,bra,ket,n,labels,coefficients)
        class(pair_buffer), intent(inout) :: self
        integer, intent(in) :: unit
        type(stream_writer), intent(inout) :: output
        integer(int64), intent(in) :: pair
        integer, intent(out) :: bra,ket,n,labels(:)
        real(real64), intent(out) :: coefficients(:)
        integer :: first, j, status
        character(256) :: message

        if (pair <= self%on_disk) then
            read(unit,iostat=status,iomsg=message) bra,ket,n
            if (status /= 0) call output%fail("Read transition pair",message,status)
        else if (self%used-self%consumed < 3) then
            call output%fail("Read transition pair","Incomplete resident pair header")
        else
            first = self%consumed+1
            bra = self%words(first)
            ket = self%words(first+1)
            n = self%words(first+2)
            self%consumed = self%consumed+3
        end if
        call require_stream(output)
        if (min(bra,ket,n) < 1 .or. n > min(size(labels),size(coefficients))) &
            call output%fail("Read transition pair","Invalid pair identity or length")
        call require_stream(output)

        if (pair <= self%on_disk) then
            read(unit,iostat=status,iomsg=message) labels(:n),coefficients(:n)
            if (status /= 0) call output%fail("Read transition coefficients",message,status)
        else if (self%used-self%consumed < 3*n) then
            call output%fail("Read transition coefficients","Incomplete resident pair payload")
        else
            first = self%consumed+1
            labels(:n) = self%words(first:first+n-1)
            first = first+n
            do j=1,n
                coefficients(j) = transfer(self%words(first:first+1),0.0_real64)
                first = first+2
            end do
            self%consumed = self%consumed + 3*n
        end if
        call require_stream(output)
    end subroutine

    subroutine finish_replay(self,unit,output)
        class(pair_buffer), intent(inout) :: self
        integer, intent(in) :: unit
        type(stream_writer), intent(inout) :: output
        integer(int64) :: position
        integer :: status

        if (unit /= -1) then
            inquire(unit=unit,pos=position,iostat=status)
            if (status /= 0) call output%fail("Replay transition pairs","Cannot locate scratch end",status)
            call require_stream(output)
            if (position-1 /= self%disk_bytes) call output%fail("Replay transition pairs","Unused scratch data")
        end if
        if (self%consumed /= self%used) call output%fail("Replay transition pairs","Unused resident data")
        call require_stream(output)
        if (allocated(self%words)) deallocate(self%words)
    end subroutine
end module transition_pair_staging
