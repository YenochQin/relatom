! Stable, bounded position windows. Keep distinct keys and reusable workspace between flushes.
module angular_window_writer
    use iso_fortran_env, only: int64,real64
    use memory_ledger, only: memory_object
    use ieee_arithmetic, only: ieee_is_finite
    use angular_sparse_storage, only: angular_sparse_header,angular_sparse_block,window_width, &
        window_order_base,default_window_power,window_max_groups,validate_t_label,validate_v_label
    use angular_window_storage, only: pack_window_directory
    use binary_stream_writer, only: stream_writer,require_stream,stream_write_metrics
    use angular_columns, only: sparse_columns
    use angular_storage_check, only: check_storage
    use input_error_handling, only: fail_file_io
    use rangular_profile, only: record_stage_seconds,stage_clock,stage_seconds,profile_enabled
    implicit none (type,external)
    private
    public :: window_builder,selected_order

    type :: records
        integer(int64), allocatable :: key(:)
        integer, allocatable :: pos(:)
        real(real64), allocatable :: value(:)
    end type
    type :: window_builder
        integer :: rank=0,width=0,block=0,used=0,base=0,unique=0
        integer(int64) :: grant=0,peak=0,payload=0,directories=0,retained=0
        type(memory_object) :: inputs,dictionary
        type(records) :: input,sorted
        type(memory_object) :: sorting,directory,positions
        integer, allocatable :: words(:)
        character(:), allocatable :: packed
        integer(int64), allocatable :: keys(:)
        integer, allocatable :: slots(:)
    contains
        procedure :: start
        procedure :: append
        procedure :: flush
        procedure :: finish
        procedure :: reserve
        procedure :: scratch_bytes
        procedure :: grow_input
        procedure :: restore_records
        procedure, private :: merge_keys
    end type
contains
    integer function selected_order() result(order)
        character(16) :: setting
        integer :: status,power
        order=window_order_base+default_window_power
        call get_environment_variable("RELATOM_ANGULAR_WINDOW_POWER",setting,status=status)
        if (status==1) return
        if (status/=0 .or. len_trim(setting)==0 .or. verify(trim(setting),"0123456789")/=0) &
            call fail_file_io("RELATOM_ANGULAR_WINDOW_POWER",status,"Expected 1 through 23")
        read(setting,*,iostat=status) power
        if (status/=0) call fail_file_io("RELATOM_ANGULAR_WINDOW_POWER",status,"Invalid integer")
        if (power<1 .or. power>23) call fail_file_io("RELATOM_ANGULAR_WINDOW_POWER",0,"Expected 1 through 23")
        order=window_order_base+power
    end function

    subroutine reserve(self,extra)
        class(window_builder), intent(inout) :: self
        integer(int64), intent(in) :: extra
        integer(int64) :: bytes
        character(160) :: message
        bytes=live_bytes(self)+extra
        self%peak=max(self%peak,bytes)
        if (bytes<=self%grant) return
        write(message,'(a,i0,a,i0,a)') "Required bytes ",bytes,", grant ",self%grant, &
            ". Reduce RELATOM_ANGULAR_WINDOW_POWER or increase sort budget"
        call fail_file_io("Angular window",0,trim(message),self%block)
    end subroutine

    subroutine start(self,h,b,block,grant,structure,out)
        class(window_builder), intent(out) :: self
        type(angular_sparse_header), intent(in) :: h
        type(angular_sparse_block), intent(inout) :: b
        integer, intent(in) :: block
        integer(int64), intent(in) :: grant
        type(sparse_columns), intent(out) :: structure
        type(stream_writer), intent(inout) :: out
        integer(int64) :: n
        self%rank=h%rank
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
        class(window_builder), intent(inout) :: self
        integer, intent(in) :: n
        integer(int64), intent(in) :: scratch
        type(memory_object) :: replacement
        type(records) :: grown
        integer :: status
        if (n<self%used .or. n>=huge(n)) call fail_file_io("Window append",0,"Reduce window width",self%block)
        ! An append beyond input capacity cannot reuse the previous radix
        ! buffer. Release it before the old and new input arrays overlap.
        if (n>size(self%input%key)) call release_sort(self)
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
        call self%inputs%touch(20_int64*self%used)
        call replacement%request('window_input',self%rank,self%block,20_int64*n,replacing=self%inputs)
        allocate(grown%key(n),grown%pos(n),grown%value(n),stat=status)
        call replacement%acquire(status,promised=20_int64*self%used)
        if (status/=0) call fail_file_io("Window append",status,"Cannot grow records",self%block)
        grown%key(:self%used)=self%input%key(:self%used)
        grown%pos(:self%used)=self%input%pos(:self%used)
        grown%value(:self%used)=self%input%value(:self%used)
        call replacement%touch(20_int64*self%used)
        call move_alloc(grown%key,self%input%key)
        call move_alloc(grown%pos,self%input%pos)
        call move_alloc(grown%value,self%input%value)
        call replacement%move_to(self%inputs)
    end subroutine

    subroutine restore_records(self,key,positions,values)
        class(window_builder), intent(inout) :: self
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
        class(window_builder), intent(inout) :: self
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
        class(window_builder), intent(in) :: self
        bytes=0
        if (allocated(self%sorted%key)) bytes=20*size(self%sorted%key,kind=int64)
        if (allocated(self%words)) bytes=bytes+4*size(self%words,kind=int64)
        if (allocated(self%packed)) bytes=bytes+len(self%packed,kind=int64)
    end function

    pure integer(int64) function live_bytes(self) result(bytes)
        class(window_builder), intent(in) :: self
        bytes=4_int64*max(1,self%width)+12*size(self%keys,kind=int64)+20*size(self%input%key,kind=int64) &
            +self%scratch_bytes()
    end function

    ! Optional headroom only, never a rejection test. With A inputs, at most A
    ! groups need 20A scratch, 8A words and 3A packed bytes. A replacement
    ! dictionary has at most D+A entries while the old D entries are live.
    pure logical function can_retain(self,a,d)
        class(window_builder), intent(in) :: self
        integer(int64), intent(in) :: a,d
        can_retain=4_int64*max(1,self%width)+63*a+24*d<=self%grant
    end function

    subroutine release_sort(self)
        class(window_builder), intent(inout) :: self
        if (.not.allocated(self%sorted%key)) return
        deallocate(self%sorted%key,self%sorted%pos,self%sorted%value)
        call self%sorting%release()
    end subroutine

    subroutine release_scratch(self)
        class(window_builder), intent(inout) :: self
        call release_sort(self)
        if (allocated(self%words)) deallocate(self%words)
        if (allocated(self%packed)) deallocate(self%packed)
        call self%directory%release()
        call self%positions%release()
    end subroutine

    subroutine resize_dictionary(self,capacity)
        class(window_builder), intent(inout) :: self
        integer(int64), intent(in) :: capacity
        type(memory_object) :: replacement
        integer(int64), allocatable :: keys(:)
        integer, allocatable :: slots(:)
        integer :: status

        call self%reserve(12*capacity)
        call replacement%request('dictionary',self%rank,self%block,12*capacity,replacing=self%dictionary)
        allocate(keys(capacity),slots(capacity),stat=status)
        call replacement%acquire(status,promised=12_int64*self%unique)
        if (status/=0) call fail_file_io("Window keys",status,"Cannot resize dictionary",self%block)
        keys(:self%unique)=self%keys(:self%unique)
        slots(:self%unique)=self%slots(:self%unique)
        call replacement%touch(12_int64*self%unique)
        call move_alloc(keys,self%keys)
        call move_alloc(slots,self%slots)
        call replacement%move_to(self%dictionary)
    end subroutine

    subroutine prepare_sort(self)
        class(window_builder), intent(inout) :: self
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
            call release_sort(self)
        end if
        call self%reserve(20*capacity)
        call self%sorting%request('window_sort',self%rank,self%block,20*capacity)
        associate(s=>self%sorted)
            allocate(s%key(capacity),s%pos(capacity),s%value(capacity),stat=status)
        end associate
        call self%sorting%acquire(status,promised=20_int64*self%used)
        if (status/=0) call fail_file_io("Window sort",status,"Cannot allocate radix scratch",self%block)
    end subroutine

    subroutine prepare_directory(self,groups)
        class(window_builder), intent(inout) :: self
        integer, intent(in) :: groups
        integer :: status
        integer(int64) :: capacity
        capacity=2_int64*groups
        if (capacity>huge(groups)) call fail_file_io("Window keys",0,"Directory too large, reduce window width",self%block)
        if (allocated(self%words)) then
            if (size(self%words)>=capacity) return
            capacity=min(int(huge(groups),int64),2*size(self%input%key,kind=int64), &
                max(capacity,3*size(self%words,kind=int64)/2))
            deallocate(self%words)
            call self%directory%release()
        end if
        call self%reserve(4*capacity)
        call self%directory%request('window_directory',self%rank,self%block,4*capacity)
        allocate(self%words(capacity),stat=status)
        call self%directory%acquire(status,promised=8_int64*groups)
        if (status/=0) call fail_file_io("Window keys",status,"Cannot allocate directory",self%block)
    end subroutine

    subroutine prepare_packed(self,bytes)
        class(window_builder), intent(inout) :: self
        integer(int64), intent(in) :: bytes
        integer :: status
        if (allocated(self%packed)) then
            if (len(self%packed,kind=int64)>=bytes) return
            deallocate(self%packed)
            call self%positions%release()
        end if
        call self%reserve(bytes)
        call self%positions%request('window_pack',self%rank,self%block,bytes)
        allocate(character(bytes) :: self%packed,stat=status)
        call self%positions%acquire(status,promised=bytes)
        if (status/=0) call fail_file_io("Window write",status,"Cannot allocate position segment",self%block)
    end subroutine

    ! Assign discovery slots in forward order before shifting any old keys.
    ! The unpacked run lengths then locate each new key in the sorted records
    ! during the backwards merge, without another array of group starts.
    subroutine merge_keys(self,groups,field)
        class(window_builder), intent(inout) :: self
        integer, intent(in) :: groups
        integer, intent(out) :: field
        integer :: i,j,g,old,slot,next,dest
        integer(int64) :: capacity
        call prepare_directory(self,groups)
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
        call self%directory%touch(8_int64*groups)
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
            call self%dictionary%touch(12_int64*next)
        end if
        call pack_window_directory(self%words,groups,next,field)
        call self%directory%touch(4_int64*abs(field))
    end subroutine

    subroutine flush(self,h,b,structure,out,path)
        class(window_builder), intent(inout) :: self
        type(angular_sparse_header), intent(in) :: h
        type(angular_sparse_block), intent(inout) :: b
        type(sparse_columns), intent(inout) :: structure
        type(stream_writer), intent(inout) :: out
        character(*), intent(in) :: path
        integer :: n,groups,i,j,p,m,used,field
        integer(int64) :: started,offset,first,sorted_at,indexed_at,prepared_at,pack_started,pack_ticks,finished
        type(stream_write_metrics) :: before
        if (structure%pending==0) return
        started=stage_clock()
        before=out%metrics
        pack_ticks=0
        n=self%used
        call prepare_sort(self)
        call self%inputs%touch(20_int64*n)
        call structure%storage%touch(4_int64*(int(structure%completed,int64)+structure%pending))
        call scatter(self%input,self%sorted,n,0)
        call self%sorting%touch(20_int64*n)
        call scatter(self%sorted,self%input,n,8)
        call scatter(self%input,self%sorted,n,16)
        call scatter(self%sorted,self%input,n,24)
        call scatter(self%input,self%sorted,n,32)
        sorted_at=stage_clock()
        groups=min(1,n)
        do i=2,n
            if (self%sorted%key(i)/=self%sorted%key(i-1)) groups=groups+1
        end do
        call self%merge_keys(groups,field)
        indexed_at=stage_clock()
        used=abs(field)
        call prepare_packed(self,3_int64*min(n,h%segment_capacity))
        call check_storage(path,32_int64+4_int64*structure%pending+4_int64*used+16_int64*n,0,self%block)
        prepared_at=stage_clock()
        call out%append([structure%pending,n,groups,field])
        call out%append(structure%rows(:structure%pending))
        call out%pad_align8()
        offset=out%tell()
        call out%append(self%words(:used))
        call out%pad_align8()
        self%directories=self%directories+(out%tell()-offset)
        offset=out%tell()
        do first=1,n,h%segment_capacity
            m=int(min(n-first+1,int(h%segment_capacity,int64)))
            if (profile_enabled) pack_started=stage_clock()
            do i=1,m
                p=self%sorted%pos(first+i-1)
                j=3*i-2
                self%packed(j:j+2)=achar(ibits(p,0,8))//achar(ibits(p,8,8))//achar(ibits(p,16,8))
            end do
            if (profile_enabled) pack_ticks=pack_ticks+(stage_clock()-pack_started)
            if (first==1) call self%positions%touch(3_int64*m)
            call out%append(self%packed(:3*m))
            call out%pad_align8()
            call out%append(self%sorted%value(first:first+m-1))
        end do
        call require_stream(out)
        self%payload=self%payload+(out%tell()-offset)
        b%contribution_count=b%contribution_count+n
        self%base=self%base+structure%pending
        structure%pending=0
        self%used=0
        call self%inputs%reusable()
        call self%sorting%reusable()
        call self%directory%reusable()
        call self%positions%reusable()
        call structure%storage%touch(4_int64*structure%completed)
        if (.not.profile_enabled) return
        finished=stage_clock()
        call record_stage_seconds("window_sort_and_write",self%block,stage_seconds(finished-started), &
            int(n,int64),storage="window")
        call record_stage_seconds("window_sort",self%block,stage_seconds(sorted_at-started),int(n,int64),storage="detail")
        call record_stage_seconds("window_dictionary",self%block,stage_seconds(indexed_at-sorted_at), &
            int(groups,int64),storage="detail")
        call record_stage_seconds("window_preflight",self%block,stage_seconds(prepared_at-indexed_at),storage="detail")
        call record_stage_seconds("window_pack",self%block,stage_seconds(pack_ticks),int(n,int64),storage="detail")
        ! Append includes the stream writes caused by draining buffers. The bytes may
        ! include a tail from the preceding window. No additional flush is introduced.
        call record_stage_seconds("window_append",self%block,stage_seconds(finished-prepared_at-pack_ticks),storage="detail")
        call record_stage_seconds("window_write_calls",self%block,stage_seconds(out%metrics%ticks-before%ticks), &
            out%metrics%calls-before%calls,storage="stream")
        call record_stage_seconds("window_write_bytes",self%block,0.0_real64,out%metrics%bytes-before%bytes,storage="stream")
    end subroutine

    subroutine finish(self,h,b,structure,out,path,labels)
        type(memory_object), optional, intent(inout) :: labels
        class(window_builder), intent(inout) :: self
        type(angular_sparse_header), intent(in) :: h
        type(angular_sparse_block), intent(inout) :: b
        type(sparse_columns), intent(inout) :: structure
        type(stream_writer), intent(inout) :: out
        character(*), intent(in) :: path
        integer :: i,c,status
        integer(int64) :: started
        character(256) :: message
        call self%flush(h,b,structure,out,path)
        call release_scratch(self)
        started=stage_clock()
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
        if (present(labels)) call labels%request('window_labels',self%rank,self%block,4_int64*self%unique)
        allocate(b%labels(self%unique),stat=status)
        if (present(labels)) call labels%acquire(status,promised=4_int64*self%unique)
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
        call check_storage(path,8_int64*(size(b%channel_offsets,kind=int64)+self%unique)+24,0,self%block)
        call out%append(b%channel_offsets)
        if (present(labels)) call labels%touch()
        call out%append(b%labels)
        call out%append(self%slots(:self%unique))
        call require_stream(out)
        b%block_end=out%tell()
        call record_stage_seconds("window_block_finalize",self%block,stage_seconds(stage_clock()-started), &
            b%group_count,storage="formal")
        call record_stage_seconds("window_peak_bytes",self%block,0.0_real64,self%peak,storage="window")
        call record_stage_seconds("sort_formal_payload_bytes",self%block,0.0_real64,self%payload,storage="window")
        call record_stage_seconds("sort_formal_directory_bytes",self%block,0.0_real64, &
            self%directories+(b%block_end-b%directory_offset),storage="window")
        call record_stage_seconds("sort_formal_sparse_bytes",self%block,0.0_real64, &
            b%directory_offset-b%sparse_offset-self%payload-self%directories,storage="window")
        deallocate(self%input%key,self%input%pos,self%input%value,self%keys,self%slots)
        call self%inputs%release()
        call self%dictionary%release()
    end subroutine
end module angular_window_writer
