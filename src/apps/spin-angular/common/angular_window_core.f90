! Stable, bounded position windows. Keep distinct keys and reusable workspace between flushes.
module angular_window_core
    use iso_fortran_env, only: int64,real64
    use ieee_arithmetic, only: ieee_is_finite
    use angular_sparse_storage, only: angular_sparse_header,angular_sparse_block,window_width, &
        window_order_base,default_window_power,window_max_groups,validate_t_label,validate_v_label
    use angular_window_storage, only: pack_window_directory
    use binary_stream_writer, only: stream_writer,require_stream
    use angular_columns, only: sparse_columns
    use angular_storage_check, only: check_storage
    use input_error_handling, only: fail_file_io
    implicit none (type,external)
    private
    public :: window_state, records, selected_order, start, live_bytes, check_reservation
    public :: allocate_records, fill_input, install_input, allocate_keys, fill_keys, install_keys
    public :: directory_capacity, create_directory, check_directory
    public :: prepare_sort, first_pass, finish_sort, discover_keys, merge_keys, pack_window_directory
    public :: prepare_output, write_rows, write_directory, pack_positions, write_segment, complete_window
    public :: prepare_labels, allocate_labels, fill_labels, write_labels, clear_window

    type :: records
        integer(int64), allocatable :: key(:)
        integer, allocatable :: pos(:)
        real(real64), allocatable :: value(:)
    end type
    type :: window_state
        integer :: width=0,block=0,used=0,base=0,unique=0
        integer(int64) :: grant=0,retained=0
        type(records) :: input,sorted
        integer, allocatable :: words(:)
        character(:), allocatable :: packed
        integer(int64), allocatable :: keys(:)
        integer, allocatable :: slots(:)
    contains
        procedure :: start
        procedure :: append
        procedure :: reserve
        procedure :: scratch_bytes
        procedure :: grow_input
        procedure :: restore_records
        procedure :: replace_input
        procedure :: replace_keys
        procedure :: release_sort
        procedure :: release_directory
        procedure :: release_packed
        procedure :: allocate_sort
        procedure :: allocate_directory
        procedure :: allocate_packed
    end type
contains
    integer function selected_order() result(order)
        use application_config, only: cfg_int
        order = window_order_base+cfg_int("window_power",default_window_power)
    end function

    subroutine reserve(self,extra)
        class(window_state), intent(inout) :: self
        integer(int64), intent(in) :: extra
        call check_reservation(self,live_bytes(self)+extra)
    end subroutine

    subroutine check_reservation(self,bytes)
        class(window_state), intent(in) :: self
        integer(int64), intent(in) :: bytes
        character(160) :: message
        if (bytes<=self%grant) return
        write(message,'(a,i0,a,i0,a)') "Required bytes ",bytes,", grant ",self%grant, &
            ". Reduce [spin-angular].window_power or increase sort budget"
        call fail_file_io("Angular window",0,trim(message),self%block)
    end subroutine

    subroutine start(self,h,b,block,grant,structure,out)
        class(window_state), intent(out) :: self
        type(angular_sparse_header), intent(in) :: h
        type(angular_sparse_block), intent(inout) :: b
        integer, intent(in) :: block
        integer(int64), intent(in) :: grant
        type(sparse_columns), intent(out) :: structure
        type(stream_writer), intent(inout) :: out
        integer(int64) :: n
        self%block=block
        self%grant=grant
        n=0
        if (h%rank<b%csf_count) n=1+(b%csf_count-1-h%rank)/h%rank_count
        self%width=int(min(int(window_width(h),int64),n*b%csf_count))
        allocate(self%keys(0),self%slots(0),self%input%key(0),self%input%pos(0),self%input%value(0))
        call self%reserve(0_int64)
        call structure%initialize(block,h%rank,h%rank_count,int(b%csf_count),max(1,self%width))
        b%local_columns=size(structure%ends)
        call out%seek(b%sparse_offset+4*(b%local_columns+1))
        call out%pad_align8()
        call require_stream(out)
        b%data_offset=out%tell()
    end subroutine

    ! Allocate the partial parent window once, or grow the normal emitter buffer.
    ! Both allocations count against the same per-rank working set.
    subroutine grow_input(self,n,scratch)
        class(window_state), intent(inout) :: self
        integer, intent(in) :: n
        integer(int64), intent(in) :: scratch
        if (n<self%used .or. n>=huge(n)) call fail_file_io("Window append",0,"Reduce window width",self%block)
        ! An append beyond input capacity cannot reuse the previous radix
        ! buffer. Release it before the old and new input arrays overlap.
        if (n>size(self%input%key)) call self%release_sort()
        ! Drop the other idle buffers as needed before retrying the grant.
        ! Geometric slack is created only under can_retain, so the old
        ! grant also covers a trim to exact capacity before input growth.
        ! During prefix import the dictionary still contains unprocessed slots.
        if (scratch==0 .and. size(self%keys)>self%unique .and. &
            .not.can_retain(self,int(n,int64),size(self%keys,kind=int64))) then
            call release_scratch(self)
            call resize_dictionary(self,int(self%unique,int64))
        end if
        if (live_bytes(self)+scratch+20_int64*n>self%grant) call release_scratch(self)
        call self%reserve(scratch+20_int64*n)
        call self%replace_input(n)
    end subroutine

    subroutine replace_input(self,n)
        class(window_state), intent(inout) :: self
        integer, intent(in) :: n
        type(records) :: grown
        integer :: status
        call allocate_records(grown,int(n,int64),status)
        call fill_input(self,grown,status)
        call install_input(self,grown)
    end subroutine

    subroutine allocate_records(grown,n,status)
        type(records), intent(out) :: grown
        integer(int64), intent(in) :: n
        integer, intent(out) :: status
        allocate(grown%key(n),grown%pos(n),grown%value(n),stat=status)
    end subroutine

    subroutine fill_input(self,grown,status)
        class(window_state), intent(in) :: self
        type(records), intent(inout) :: grown
        integer, intent(in) :: status
        if (status/=0) call fail_file_io("Window append",status,"Cannot grow records",self%block)
        grown%key(:self%used)=self%input%key(:self%used)
        grown%pos(:self%used)=self%input%pos(:self%used)
        grown%value(:self%used)=self%input%value(:self%used)
    end subroutine

    subroutine install_input(self,grown)
        class(window_state), intent(inout) :: self
        type(records), intent(inout) :: grown
        call move_alloc(grown%key,self%input%key)
        call move_alloc(grown%pos,self%input%pos)
        call move_alloc(grown%value,self%input%value)
    end subroutine

    subroutine restore_records(self,key,positions,values)
        class(window_state), intent(inout) :: self
        integer(int64), intent(in) :: key
        integer, intent(in) :: positions(:)
        real(real64), intent(in) :: values(:)
        integer :: first,last
        if (size(positions)/=size(values) .or. size(positions)>size(self%input%key)-self%used) &
            call fail_file_io("Window LBL",0,"Invalid tail extent",self%block)
        first=self%used+1
        last=self%used+size(positions)
        self%input%key(first:last)=key
        self%input%pos(first:last)=positions-1
        self%input%value(first:last)=values
        self%used=last
    end subroutine

    subroutine append(self,structure,column,row,position,channel,label,value)
        class(window_state), intent(inout) :: self
        type(sparse_columns), intent(in) :: structure
        integer, intent(in) :: column,row,position,channel,label
        real(real64), intent(in) :: value
        integer :: n,local
        local=structure%completed+merge(0,1,row==column)
        if (position/=self%base+structure%pending .or. structure%pending<1 .or. position/=structure%count .or. &
            column/=structure%rank+1+(local-1)*structure%ranks .or. (channel==31 .and. column==row) .or. &
            channel<31 .or. channel>99 .or. label<=0 .or. .not.ieee_is_finite(value)) &
            call fail_file_io("Window append",0,"Invalid pair",self%block)
        if (row/=structure%rows(structure%pending)) call fail_file_io("Window append",0,"Wrong row",self%block)
        if (self%used==size(self%input%key)) then
            if (self%used>=huge(n)-1) call fail_file_io("Window append",0,"Reduce window width",self%block)
            n=int(min(huge(n)-1_int64,max(64_int64,3_int64*self%used/2)))
            call self%grow_input(n,0_int64)
        end if
        self%used=self%used+1
        self%input%key(self%used)=shiftl(int(channel-31,int64),32)+label
        self%input%pos(self%used)=structure%pending-1
        self%input%value(self%used)=value
    end subroutine

    ! Five stable byte passes: LAB (least significant first), then the channel.
    subroutine scatter(src,dst,n,shift)
        type(records), intent(in) :: src
        type(records), intent(inout) :: dst
        integer, intent(in) :: n,shift
        integer :: cursor(0:255),i,k,j,next
        cursor=0
        do i=1,n
            k=int(ibits(src%key(i),shift,8))
            cursor(k)=cursor(k)+1
        end do
        next=1
        do k=0,255
            j=cursor(k)
            cursor(k)=next
            next=next+j
        end do
        do i=1,n
            k=int(ibits(src%key(i),shift,8))
            j=cursor(k)
            dst%key(j)=src%key(i)
            dst%pos(j)=src%pos(i)
            dst%value(j)=src%value(i)
            cursor(k)=j+1
        end do
    end subroutine

    pure integer(int64) function scratch_bytes(self) result(bytes)
        class(window_state), intent(in) :: self
        bytes=0
        if (allocated(self%sorted%key)) bytes=20*size(self%sorted%key,kind=int64)
        if (allocated(self%words)) bytes=bytes+4*size(self%words,kind=int64)
        if (allocated(self%packed)) bytes=bytes+len(self%packed,kind=int64)
    end function

    pure integer(int64) function live_bytes(self) result(bytes)
        class(window_state), intent(in) :: self
        bytes=4_int64*max(1,self%width)+12*size(self%keys,kind=int64)+20*size(self%input%key,kind=int64) &
            +self%scratch_bytes()
    end function

    ! Optional headroom only, never a rejection test. With A inputs, at most A
    ! groups need 20A scratch, 8A words and 3A packed bytes. A replacement
    ! dictionary has at most D+A entries while the old D entries are live.
    pure logical function can_retain(self,a,d)
        class(window_state), intent(in) :: self
        integer(int64), intent(in) :: a,d
        can_retain=4_int64*max(1,self%width)+63*a+24*d<=self%grant
    end function

    subroutine release_sort(self)
        class(window_state), intent(inout) :: self
        if (.not.allocated(self%sorted%key)) return
        deallocate(self%sorted%key,self%sorted%pos,self%sorted%value)
    end subroutine

    subroutine release_directory(self)
        class(window_state), intent(inout) :: self
        deallocate(self%words)
    end subroutine

    subroutine release_packed(self)
        class(window_state), intent(inout) :: self
        deallocate(self%packed)
    end subroutine

    subroutine release_scratch(self)
        class(window_state), intent(inout) :: self
        if (allocated(self%sorted%key)) call self%release_sort()
        if (allocated(self%words)) call self%release_directory()
        if (allocated(self%packed)) call self%release_packed()
    end subroutine

    subroutine resize_dictionary(self,capacity)
        class(window_state), intent(inout) :: self
        integer(int64), intent(in) :: capacity
        call self%reserve(12*capacity)
        call self%replace_keys(capacity)
    end subroutine

    subroutine replace_keys(self,capacity)
        class(window_state), intent(inout) :: self
        integer(int64), intent(in) :: capacity
        integer(int64), allocatable :: keys(:)
        integer, allocatable :: slots(:)
        integer :: status
        call allocate_keys(capacity,keys,slots,status)
        call fill_keys(self,keys,slots,status)
        call install_keys(self,keys,slots)
    end subroutine

    subroutine allocate_keys(capacity,keys,slots,status)
        integer(int64), intent(in) :: capacity
        integer(int64), allocatable, intent(out) :: keys(:)
        integer, allocatable, intent(out) :: slots(:)
        integer, intent(out) :: status
        allocate(keys(capacity),slots(capacity),stat=status)
    end subroutine

    subroutine fill_keys(self,keys,slots,status)
        class(window_state), intent(in) :: self
        integer(int64), intent(out) :: keys(:)
        integer, intent(out) :: slots(:)
        integer, intent(in) :: status
        if (status/=0) call fail_file_io("Window keys",status,"Cannot resize dictionary",self%block)
        keys(:self%unique)=self%keys(:self%unique)
        slots(:self%unique)=self%slots(:self%unique)
    end subroutine

    subroutine install_keys(self,keys,slots)
        class(window_state), intent(inout) :: self
        integer(int64), allocatable, intent(inout) :: keys(:)
        integer, allocatable, intent(inout) :: slots(:)
        call move_alloc(keys,self%keys)
        call move_alloc(slots,self%slots)
    end subroutine

    subroutine prepare_sort(self)
        class(window_state), intent(inout) :: self
        integer(int64) :: capacity
        integer :: status

        ! The conservative bound concerns reuse only. In a tight grant use
        ! exact transient sizes and the original allocation order.
        if (.not.can_retain(self,size(self%input%key,kind=int64),size(self%keys,kind=int64))) &
            call release_scratch(self)
        capacity=self%used
        if (allocated(self%sorted%key)) then
            if (size(self%sorted%key)>=self%used) return
            ! Keep a high-water mark without multiplying the largest scratch allocation.
            call self%release_sort()
        end if
        call self%reserve(20*capacity)
        call self%allocate_sort(capacity,status)
        if (status/=0) call fail_file_io("Window sort",status,"Cannot allocate radix scratch",self%block)
    end subroutine

    function directory_capacity(self,groups) result(capacity)
        class(window_state), intent(inout) :: self
        integer, intent(in) :: groups
        integer(int64) :: capacity
        capacity=2_int64*groups
        if (capacity>huge(groups)) call fail_file_io("Window keys",0,"Directory too large, reduce window width",self%block)
        if (allocated(self%words)) then
            if (size(self%words)>=capacity) then
                ! Zero is a valid first allocation for an empty window.
                capacity = -1
                return
            end if
            capacity=min(int(huge(groups),int64),2*size(self%input%key,kind=int64), &
                max(capacity,3*size(self%words,kind=int64)/2))
            call self%release_directory()
        end if
        call self%reserve(4*capacity)
    end function

    subroutine prepare_packed(self,bytes)
        class(window_state), intent(inout) :: self
        integer(int64), intent(in) :: bytes
        integer :: status
        if (allocated(self%packed)) then
            if (len(self%packed,kind=int64)>=bytes) return
            call self%release_packed()
        end if
        call self%reserve(bytes)
        call self%allocate_packed(bytes,status)
        if (status/=0) call fail_file_io("Window write",status,"Cannot allocate position segment",self%block)
    end subroutine

    subroutine allocate_sort(self,capacity,status)
        class(window_state), intent(inout) :: self
        integer(int64), intent(in) :: capacity
        integer, intent(out) :: status
        call allocate_records(self%sorted,capacity,status)
    end subroutine

    subroutine allocate_directory(self,groups)
        class(window_state), intent(inout) :: self
        integer, intent(in) :: groups
        integer(int64) :: capacity
        integer :: status
        capacity = directory_capacity(self,groups)
        if (capacity<0) return
        call create_directory(self,capacity,status)
        call check_directory(self,status)
    end subroutine

    subroutine create_directory(self,capacity,status)
        class(window_state), intent(inout) :: self
        integer(int64), intent(in) :: capacity
        integer, intent(out) :: status
        allocate(self%words(capacity),stat=status)
    end subroutine

    subroutine check_directory(self,status)
        class(window_state), intent(in) :: self
        integer, intent(in) :: status
        if (status/=0) call fail_file_io("Window keys",status,"Cannot allocate directory",self%block)
    end subroutine

    subroutine allocate_packed(self,bytes,status)
        class(window_state), intent(inout) :: self
        integer(int64), intent(in) :: bytes
        integer, intent(out) :: status
        allocate(character(bytes) :: self%packed,stat=status)
    end subroutine

    subroutine first_pass(self)
        class(window_state), intent(inout) :: self
        call scatter(self%input,self%sorted,self%used,0)
    end subroutine

    subroutine finish_sort(self)
        class(window_state), intent(inout) :: self
        integer :: n
        n=self%used
        call scatter(self%sorted,self%input,n,8)
        call scatter(self%input,self%sorted,n,16)
        call scatter(self%sorted,self%input,n,24)
        call scatter(self%input,self%sorted,n,32)
    end subroutine

    ! Assign discovery slots in forward order before shifting any old keys.
    ! The unpacked run lengths then locate each new key in the sorted records
    ! during the backwards merge, without another array of group starts.
    subroutine discover_keys(self,groups,next)
        class(window_state), intent(inout) :: self
        integer, intent(out) :: groups,next
        integer :: i,j,g,old,slot,n
        n=self%used
        groups=min(1,n)
        do i=2,n
            if (self%sorted%key(i)/=self%sorted%key(i-1)) groups=groups+1
        end do
        call self%allocate_directory(groups)
        old=1
        i=1
        next=self%unique
        do g=1,groups
            do while (old<=self%unique)
                if (self%keys(old)>=self%sorted%key(i)) exit
                old=old+1
            end do
            slot=0
            if (old<=self%unique) then
                if (self%keys(old)==self%sorted%key(i)) slot=self%slots(old)
            end if
            if (slot==0) then
                if (next>=window_max_groups) call fail_file_io("Window keys",0,"Dictionary capacity exceeded",self%block)
                next=next+1
                slot=next
            end if
            j=i+1
            do while (j<=self%used)
                if (self%sorted%key(j)/=self%sorted%key(i)) exit
                j=j+1
            end do
            self%words(2*g-1)=slot
            self%words(2*g)=j-i
            i=j
        end do
    end subroutine

    subroutine merge_keys(self,groups,next)
        class(window_state), intent(inout) :: self
        integer, intent(in) :: groups,next
        integer :: old,dest,i,g,slot
        integer(int64) :: capacity
        if (next>self%unique) then
            capacity=size(self%keys,kind=int64)
            if (next>capacity) then
                capacity=min(int(window_max_groups,int64),max(int(next,int64),3*capacity/2))
                ! Extra slots must leave room for the current merge and a
                ! later exact flush. Otherwise fall back before reserve().
                if (live_bytes(self)+12*capacity>self%grant .or. &
                    .not.can_retain(self,size(self%input%key,kind=int64),capacity)) capacity=next
                call resize_dictionary(self,capacity)
            end if
            old=self%unique
            dest=next
            i=self%used
            do g=groups,1,-1
                slot=self%words(2*g-1)
                if (slot>self%unique) then
                    do while (old>0)
                        if (self%keys(old)<self%sorted%key(i)) exit
                        self%keys(dest)=self%keys(old)
                        self%slots(dest)=self%slots(old)
                        dest=dest-1
                        old=old-1
                    end do
                    self%keys(dest)=self%sorted%key(i)
                    self%slots(dest)=slot
                    dest=dest-1
                end if
                i=i-self%words(2*g)
            end do
            self%unique=next
        end if
    end subroutine

    subroutine prepare_output(self,h,structure,path,field)
        class(window_state), intent(inout) :: self
        type(angular_sparse_header), intent(in) :: h
        type(sparse_columns), intent(in) :: structure
        character(*), intent(in) :: path
        integer, intent(in) :: field
        call prepare_packed(self,3_int64*min(self%used,h%segment_capacity))
        call check_storage(path,32_int64+4_int64*structure%pending+4_int64*abs(field)+16_int64*self%used,self%block)
    end subroutine

    subroutine write_rows(out,structure,n,groups,field)
        type(stream_writer), intent(inout) :: out
        type(sparse_columns), intent(in) :: structure
        integer, intent(in) :: n,groups,field
        call out%append([structure%pending,n,groups,field])
        call out%append(structure%rows(:structure%pending))
        call out%pad_align8()
    end subroutine

    subroutine write_directory(self,out,field)
        class(window_state), intent(in) :: self
        type(stream_writer), intent(inout) :: out
        integer, intent(in) :: field
        call out%append(self%words(:abs(field)))
        call out%pad_align8()
    end subroutine

    subroutine pack_positions(self,first,m)
        class(window_state), intent(inout) :: self
        integer(int64), intent(in) :: first
        integer, intent(in) :: m
        integer :: i,j,p
        do i=1,m
            p=self%sorted%pos(first+i-1)
            j=3*i-2
            self%packed(j:j+2)=achar(ibits(p,0,8))//achar(ibits(p,8,8))//achar(ibits(p,16,8))
        end do
    end subroutine

    subroutine write_segment(self,out,first,m)
        class(window_state), intent(in) :: self
        type(stream_writer), intent(inout) :: out
        integer(int64), intent(in) :: first
        integer, intent(in) :: m
        call out%append(self%packed(:3*m))
        call out%pad_align8()
        call out%append(self%sorted%value(first:first+m-1))
    end subroutine

    subroutine complete_window(self,b,structure)
        class(window_state), intent(inout) :: self
        type(angular_sparse_block), intent(inout) :: b
        type(sparse_columns), intent(inout) :: structure
        b%contribution_count=b%contribution_count+self%used
        self%base=self%base+structure%pending
        structure%pending=0
        self%used=0
    end subroutine

    subroutine prepare_labels(self,b,structure,out)
        class(window_state), intent(inout) :: self
        type(angular_sparse_block), intent(inout) :: b
        type(sparse_columns), intent(in) :: structure
        type(stream_writer), intent(inout) :: out
        call release_scratch(self)
        if (self%base/=structure%count .or. self%used/=0) call fail_file_io("Window",0,"Bad position total",self%block)
        b%sparse_positions=structure%count
        b%group_count=self%unique
        b%directory_offset=out%tell()
        call out%seek(b%sparse_offset)
        call out%append(0)
        call out%append(structure%ends)
        call out%pad_align8()
        if (out%tell()/=b%data_offset) call fail_file_io("Window",0,"Invalid column extent",self%block)
        call out%seek(b%directory_offset)
        call self%reserve(4_int64*self%unique)
    end subroutine

    subroutine allocate_labels(self,b,status)
        class(window_state), intent(in) :: self
        type(angular_sparse_block), intent(inout) :: b
        integer, intent(out) :: status
        allocate(b%labels(self%unique),stat=status)
    end subroutine

    subroutine fill_labels(self,h,b,out,path,status)
        class(window_state), intent(in) :: self
        type(angular_sparse_header), intent(in) :: h
        type(angular_sparse_block), intent(inout) :: b
        type(stream_writer), intent(inout) :: out
        character(*), intent(in) :: path
        integer, intent(in) :: status
        integer :: i,c
        character(256) :: message
        if (status/=0) call fail_file_io("Window",status,"Cannot allocate integral labels",self%block)
        i=1
        do c=1,size(b%channel_offsets)-1
            do while (i<=self%unique)
                if (shiftr(self%keys(i),32)/=c-1) exit
                b%labels(i)=int(ibits(self%keys(i),0,31))
                if (c==1) then
                    call validate_t_label(h,b%labels(i),message)
                else
                    call validate_v_label(h,int(c-2,int64),b%labels(i),message)
                end if
                if (message/="") call fail_file_io("Window dictionary",0,message,self%block)
                i=i+1
            end do
            b%channel_offsets(c+1)=i-1
        end do
        if (i/=self%unique+1) call fail_file_io("Window dictionary",0,"Invalid channel",self%block)
        call check_storage(path,8_int64*(size(b%channel_offsets,kind=int64)+self%unique)+24,self%block)
        call out%append(b%channel_offsets)
    end subroutine

    subroutine write_labels(self,b,out)
        class(window_state), intent(in) :: self
        type(angular_sparse_block), intent(inout) :: b
        type(stream_writer), intent(inout) :: out
        call out%append(b%labels)
        call out%append(self%slots(:self%unique))
        call require_stream(out)
        b%block_end=out%tell()
    end subroutine

    subroutine clear_window(self)
        class(window_state), intent(inout) :: self
        deallocate(self%input%key,self%input%pos,self%input%value,self%keys,self%slots)
    end subroutine
end module angular_window_core
