! Stable, bounded position windows. Only the distinct integral keys survive a flush.
module angular_window_writer
    use iso_fortran_env, only: int64,real64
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
        integer :: width=0,block=0,used=0,base=0,unique=0
        integer(int64) :: grant=0,peak=0,payload=0,directories=0,retained=0
        type(records) :: input
        integer(int64), allocatable :: keys(:)
        integer, allocatable :: slots(:)
    contains
        procedure :: start
        procedure :: append
        procedure :: flush
        procedure :: finish
        procedure :: reserve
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
        bytes=extra+4_int64*self%width+12*size(self%keys,kind=int64)+20*size(self%input%key,kind=int64)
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
        type(records) :: grown
        integer :: status
        if (n<self%used .or. n>=huge(n)) call fail_file_io("Window append",0,"Reduce window width",self%block)
        call self%reserve(scratch+20_int64*n)
        allocate(grown%key(n),grown%pos(n),grown%value(n),stat=status)
        if (status/=0) call fail_file_io("Window append",status,"Cannot grow records",self%block)
        grown%key(:self%used)=self%input%key(:self%used)
        grown%pos(:self%used)=self%input%pos(:self%used)
        grown%value(:self%used)=self%input%value(:self%used)
        call move_alloc(grown%key,self%input%key)
        call move_alloc(grown%pos,self%input%pos)
        call move_alloc(grown%value,self%input%value)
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

    ! Merge just the dictionaries, never old contributions. Preserve existing slot IDs.
    subroutine merge_keys(self,sorted,groups,words,field)
        class(window_builder), intent(inout) :: self
        type(records), intent(in) :: sorted
        integer, intent(in) :: groups
        integer, allocatable, intent(out) :: words(:)
        integer, intent(out) :: field
        integer(int64), allocatable :: keys(:)
        integer, allocatable :: slots(:)
        integer :: i,j,k,used,previous,slot,next,status
        integer(int64) :: n
        if (2_int64*groups>huge(field)) &
            call fail_file_io("Window keys",0,"Directory too large, reduce window width",self%block)
        n=min(int(window_max_groups,int64),int(self%unique,int64)+groups)
        call self%reserve(20_int64*self%used+12_int64*n+8_int64*groups)
        allocate(keys(n),slots(n),words(2*groups),stat=status)
        if (status/=0) call fail_file_io("Window keys",status,"Cannot grow dictionary",self%block)
        i=1
        k=0
        used=0
        previous=1
        next=self%unique
        do while (i<=self%used)
            do while (previous<=self%unique)
                if (self%keys(previous)>=sorted%key(i)) exit
                k=k+1
                keys(k)=self%keys(previous)
                slots(k)=self%slots(previous)
                previous=previous+1
            end do
            slot=0
            if (previous<=self%unique) then
                if (self%keys(previous)==sorted%key(i)) then
                    slot=self%slots(previous)
                    previous=previous+1
                end if
            end if
            if (slot==0) then
                if (next>=window_max_groups) call fail_file_io("Window keys",0,"Dictionary capacity exceeded",self%block)
                next=next+1
                slot=next
            end if
            k=k+1
            keys(k)=sorted%key(i)
            slots(k)=slot
            j=i+1
            do while (j<=self%used)
                if (sorted%key(j)/=sorted%key(i)) exit
                j=j+1
            end do
            words(used+1)=slot
            words(used+2)=j-i
            used=used+2
            i=j
        end do
        keys(k+1:next)=self%keys(previous:self%unique)
        slots(k+1:next)=self%slots(previous:self%unique)
        self%unique=next
        call pack_window_directory(words,groups,next,field)
        call move_alloc(keys,self%keys)
        call move_alloc(slots,self%slots)
    end subroutine

    subroutine flush(self,h,b,structure,out,path)
        class(window_builder), intent(inout) :: self
        type(angular_sparse_header), intent(in) :: h
        type(angular_sparse_block), intent(inout) :: b
        type(sparse_columns), intent(inout) :: structure
        type(stream_writer), intent(inout) :: out
        character(*), intent(in) :: path
        type(records) :: sorted
        integer, allocatable :: words(:)
        character(:), allocatable :: packed
        integer :: n,status,groups,i,j,p,m,used,field
        integer(int64) :: started,offset,first,sorted_at,indexed_at,prepared_at,pack_started,pack_ticks,finished
        type(stream_write_metrics) :: before
        if (structure%pending==0) return
        started=stage_clock()
        before=out%metrics
        pack_ticks=0
        n=self%used
        call self%reserve(20_int64*n)
        allocate(sorted%key(n),sorted%pos(n),sorted%value(n),stat=status)
        if (status/=0) call fail_file_io("Window sort",status,"Cannot allocate radix scratch",self%block)
        call scatter(self%input,sorted,n,0)
        call scatter(sorted,self%input,n,8)
        call scatter(self%input,sorted,n,16)
        call scatter(sorted,self%input,n,24)
        call scatter(self%input,sorted,n,32)
        sorted_at=stage_clock()
        groups=min(1,n)
        do i=2,n
            if (sorted%key(i)/=sorted%key(i-1)) groups=groups+1
        end do
        call self%merge_keys(sorted,groups,words,field)
        indexed_at=stage_clock()
        used=abs(field)
        call self%reserve(20_int64*n+8_int64*groups+3_int64*min(n,h%segment_capacity))
        allocate(character(3*min(n,h%segment_capacity)) :: packed,stat=status)
        if (status/=0) call fail_file_io("Window write",status,"Cannot allocate position segment",self%block)
        call check_storage(path,32_int64+4_int64*structure%pending+4_int64*used+16_int64*n,0,self%block)
        prepared_at=stage_clock()
        call out%append([structure%pending,n,groups,field])
        call out%append(structure%rows(:structure%pending))
        call out%pad_align8()
        offset=out%tell()
        call out%append(words(:used))
        call out%pad_align8()
        self%directories=self%directories+(out%tell()-offset)
        offset=out%tell()
        do first=1,n,h%segment_capacity
            m=int(min(n-first+1,int(h%segment_capacity,int64)))
            if (profile_enabled) pack_started=stage_clock()
            do i=1,m
                p=sorted%pos(first+i-1)
                j=3*i-2
                packed(j:j+2)=achar(ibits(p,0,8))//achar(ibits(p,8,8))//achar(ibits(p,16,8))
            end do
            if (profile_enabled) pack_ticks=pack_ticks+(stage_clock()-pack_started)
            call out%append(packed(:3*m))
            call out%pad_align8()
            call out%append(sorted%value(first:first+m-1))
        end do
        call require_stream(out)
        self%payload=self%payload+(out%tell()-offset)
        b%contribution_count=b%contribution_count+n
        self%base=self%base+structure%pending
        structure%pending=0
        self%used=0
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

    subroutine finish(self,h,b,structure,out,path)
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
        allocate(b%labels(self%unique),stat=status)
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
    end subroutine
end module angular_window_writer
