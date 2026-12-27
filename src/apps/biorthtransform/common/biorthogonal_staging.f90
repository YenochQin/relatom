module biorthogonal_staging
    use iso_fortran_env, only: int32, int64, real64
    use biorthogonal_subshell_layout, only: max_biorthogonal_kappa_groups
    use biorthogonal_angular_cache, only: fail_cache_output
    use memory_budget, only: checked_add,checked_product
    use memory_settings, only: memory_policy, read_memory_policy
    implicit none (type, external)
    private
    public :: begin_staging, append_transfer, collect_transfers, staging_bytes, segment_capacity, drain_staging

    type :: staging_buffer
        integer(int32), allocatable :: bra(:), ket(:), label(:)
        real(real64), allocatable :: weight(:)
        integer :: used = 0, unit = -1
        integer(int64) :: spilled = 0
    end type
    type(staging_buffer) :: buffers(max_biorthogonal_kappa_groups)
    integer :: capacity
    integer(int64), parameter :: row_bytes = 20
    integer(int64), protected :: staging_bytes = 0
    integer(int64), public, protected :: scratch_live=0,scratch_peak=0,scratch_written=0,staging_peak=0
    integer(int64) :: staging_limit
contains
    integer function segment_capacity() result(n)
        character(32) :: value
        integer :: status
        call get_environment_variable("RELATOM_BIORTH_BATCH",value,status=status)
        n = 4096
        if (status == 1) return
        if (status /= 0 .or. verify(trim(value),"0123456789") /= 0) call fail_cache_output("Invalid RELATOM_BIORTH_BATCH")
        read(value,*,iostat=status) n
        if (status /= 0) call fail_cache_output("Invalid RELATOM_BIORTH_BATCH")
        if (n < 1) call fail_cache_output("RELATOM_BIORTH_BATCH must be positive")
    end function

    subroutine begin_staging(groups,limit)
        integer(int64), optional, intent(in) :: limit
        integer, intent(in) :: groups
        type(memory_policy) :: policy
        if (staging_bytes /= 0 .or. scratch_live /= 0) call fail_cache_output("Unconsumed biorthogonal records")
        if (groups < 0 .or. groups > size(buffers)) call fail_cache_output("Invalid biorthogonal group count")
        if (present(limit)) then
            staging_limit = limit
        else
            policy = read_memory_policy("RELATOM_ANGULAR_SORT_MIB",.false.)
            staging_limit = policy%cap
        end if
        scratch_written = 0
        scratch_peak = 0
        staging_peak = 0
        capacity = segment_capacity()
        ! Empty groups never allocate. With less than one slot per group,
        ! charge a single slot only to the groups that receive records.
        if (staging_limit >= 0) capacity = int(min(int(capacity,int64), &
            max(1_int64,staging_limit/(row_bytes*max(1,groups)))))
    end subroutine

    subroutine append_transfer(group,bra,ket,label,weight)
        integer, intent(in) :: group,bra,ket,label
        real(real64), intent(in) :: weight
        integer :: status
        associate (buf => buffers(group))
            if (.not.allocated(buf%bra)) then
                if (staging_limit >= 0 .and. row_bytes*capacity > staging_limit-staging_bytes) &
                    call fail_cache_output("Insufficient biorthogonal staging budget")
                allocate(buf%bra(capacity),buf%ket(capacity),buf%label(capacity),buf%weight(capacity),stat=status)
                if (status /= 0) call fail_cache_output("Cannot allocate biorthogonal staging",status)
                staging_bytes = staging_bytes + row_bytes*capacity
                staging_peak = max(staging_peak,staging_bytes)
            end if
            if (buf%used == capacity) call spill(buf)
            buf%used = buf%used + 1
            buf%bra(buf%used) = bra
            buf%ket(buf%used) = ket
            buf%label(buf%used) = label
            buf%weight(buf%used) = weight
        end associate
    end subroutine

    ! Private batches are read on the same unit with the same native conversion.
    ! Only the final drained batch can be short.
    subroutine spill(buf)
        type(staging_buffer), intent(inout) :: buf
        integer :: status,n
        character(512) :: message
        n = buf%used
        if (n == 0) return
        if (buf%unit == -1) then
            open(newunit=buf%unit,status="scratch",form="unformatted",access="stream",iostat=status,iomsg=message)
            if (status /= 0) call fail_cache_output("Open spill: "//message,status)
        end if
        write(buf%unit,iostat=status,iomsg=message) buf%bra(:n),buf%ket(:n),buf%label(:n),buf%weight(:n)
        if (status /= 0) call fail_cache_output("Write spill: "//message,status)
        scratch_live = checked_add(scratch_live,row_bytes*n)
        scratch_written = checked_add(scratch_written,row_bytes*n)
        if (min(scratch_live,scratch_written)<0) call fail_cache_output("Biorthogonal scratch size overflow")
        scratch_peak = max(scratch_peak,scratch_live)
        buf%spilled = buf%spilled+n
        buf%used = 0
    end subroutine

    subroutine release_buffer(buf)
        type(staging_buffer), intent(inout) :: buf
        deallocate(buf%bra,buf%ket,buf%label,buf%weight)
        staging_bytes = staging_bytes-row_bytes*capacity
    end subroutine

    subroutine drain_staging()
        integer :: i
        do i = 1,size(buffers)
            if (.not.allocated(buffers(i)%bra)) cycle
            if (buffers(i)%used > 0) call spill(buffers(i))
            call release_buffer(buffers(i))
        end do
    end subroutine

    subroutine collect_transfers(group,bra,ket,labels,weights)
        integer, intent(in) :: group
        integer(int32), intent(out) :: bra(:),ket(:),labels(:)
        real(real64), intent(out) :: weights(:)
        integer :: status
        integer(int64) :: first,last
        character(512) :: message
        associate (buf => buffers(group))
            if (buf%spilled+buf%used /= size(bra,kind=int64)) call fail_cache_output("Biorthogonal staging count mismatch")
            if (buf%spilled > 0) then
                rewind(buf%unit,iostat=status,iomsg=message)
                if (status /= 0) call fail_cache_output("Rewind spill: "//message,status)
                do first=1,buf%spilled,capacity
                    last = min(first+capacity-1,buf%spilled)
                    read(buf%unit,iostat=status,iomsg=message) bra(first:last),ket(first:last),labels(first:last), &
                        weights(first:last)
                    if (status /= 0) call fail_cache_output("Read spill: "//message,status)
                end do
                close(buf%unit,iostat=status,iomsg=message)
                if (status /= 0) call fail_cache_output("Close spill: "//message,status)
                scratch_live = scratch_live-checked_product(row_bytes,buf%spilled)
                if (scratch_live < 0) call fail_cache_output("Biorthogonal scratch accounting")
                buf%unit = -1
            end if
            if (buf%used > 0) then
                first = buf%spilled+1
                bra(first:) = buf%bra(:buf%used)
                ket(first:) = buf%ket(:buf%used)
                labels(first:) = buf%label(:buf%used)
                weights(first:) = buf%weight(:buf%used)
                call release_buffer(buf)
            end if
            buf%used = 0
            buf%spilled = 0
        end associate
    end subroutine
end module biorthogonal_staging
