module biorthogonal_staging
    use iso_fortran_env, only: int32, int64, real64
    use biorthogonal_subshell_layout, only: max_biorthogonal_kappa_groups
    use memory_settings, only: memory_policy, read_memory_policy
    implicit none (type, external)
    private
    public :: begin_staging, append_transfer, collect_transfers, staging_bytes, segment_capacity, drain_staging

    type :: contribution
        integer(int32) :: bra, ket, label
        real(real64) :: weight
    end type
    type :: staging_buffer
        type(contribution), allocatable :: rows(:)
        integer :: used = 0, spilled = 0, unit = 0
    end type
    type(staging_buffer) :: buffers(max_biorthogonal_kappa_groups)
    integer :: capacity
    integer(int64), parameter :: row_bytes = storage_size(contribution(0,0,0,0.0_real64))/8
    integer(int64), protected :: staging_bytes = 0
contains
    integer function segment_capacity() result(n)
        character(32) :: value
        integer :: status
        call get_environment_variable("RELATOM_BIORTH_BATCH",value,status=status)
        n = 4096
        if (status == 1) return
        if (status /= 0 .or. verify(trim(value),"0123456789") /= 0) error stop "Invalid RELATOM_BIORTH_BATCH"
        read(value,*,iostat=status) n
        if (status /= 0) error stop "Invalid RELATOM_BIORTH_BATCH"
        if (n < 1) error stop "RELATOM_BIORTH_BATCH must be positive"
    end function

    subroutine begin_staging(groups)
        integer, intent(in) :: groups
        type(memory_policy) :: policy
        if (staging_bytes /= 0) error stop "Unconsumed biorthogonal records"
        policy = read_memory_policy("RELATOM_ANGULAR_SORT_MIB",.false.)
        capacity = segment_capacity()
        if (policy%cap >= 0) capacity = int(min(int(capacity,int64),policy%cap/(row_bytes*max(1,groups))))
        if (capacity < 1) error stop "Insufficient biorthogonal staging budget"
    end subroutine

    subroutine append_transfer(group,bra,ket,label,weight)
        integer, intent(in) :: group,bra,ket,label
        real(real64), intent(in) :: weight
        associate (buf => buffers(group))
            if (.not.allocated(buf%rows)) then
                allocate(buf%rows(capacity))
                staging_bytes = staging_bytes + row_bytes*capacity
            end if
            if (buf%used == capacity) call spill(buf)
            buf%used = buf%used + 1
            buf%rows(buf%used) = contribution(bra,ket,label,weight)
        end associate
    end subroutine

    subroutine spill(buf)
        type(staging_buffer), intent(inout) :: buf
        if (buf%spilled == 0) open(newunit=buf%unit,status="scratch",form="unformatted",access="stream")
        write(buf%unit) buf%rows(:buf%used)
        buf%spilled = buf%spilled + buf%used
        buf%used = 0
    end subroutine

    ! Release pending batches if they would prevent an otherwise affordable whole-group sort.
    subroutine drain_staging()
        integer :: i
        do i = 1,size(buffers)
            if (.not.allocated(buffers(i)%rows)) cycle
            call spill(buffers(i))
            deallocate(buffers(i)%rows)
        end do
        staging_bytes = 0
    end subroutine

    subroutine collect_transfers(group,bra,ket,labels,weights)
        integer, intent(in) :: group
        integer(int32), intent(out) :: bra(:),ket(:),labels(:)
        real(real64), intent(out) :: weights(:)
        integer :: i
        associate (buf => buffers(group))
            if (buf%spilled+buf%used /= size(bra)) error stop "Biorthogonal staging count mismatch"
            if (buf%spilled > 0) then
                read(buf%unit,pos=1) (bra(i),ket(i),labels(i),weights(i),i=1,buf%spilled)
                close(buf%unit)
            end if
            if (buf%used == 0) then
                buf%spilled = 0
                return
            end if
            i = buf%spilled+1
            bra(i:) = buf%rows(:buf%used)%bra
            ket(i:) = buf%rows(:buf%used)%ket
            labels(i:) = buf%rows(:buf%used)%label
            weights(i:) = buf%rows(:buf%used)%weight
            deallocate(buf%rows)
            staging_bytes = staging_bytes - row_bytes*capacity
            buf%used = 0
            buf%spilled = 0
        end associate
    end subroutine
end module biorthogonal_staging
