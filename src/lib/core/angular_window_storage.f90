! Windowed CSC uses the existing envelope and footer. Offsets below are zero based.
module angular_window_storage
    use iso_fortran_env, only: int64, real64
    use memory_ledger, only: memory_object
    use ieee_arithmetic, only: ieee_is_finite
    use angular_sparse_storage, only: angular_sparse_file,angular_sparse_header,angular_sparse_block, &
        window_width,validate_t_label,validate_v_label,sparse_is_diagonal_position
    use binary_stream_codec, only: read_i32_at,get_i64,get_f64,checked_align8,little_endian
    use input_error_handling, only: fail_file_io
    implicit none (type,external)
    private
    public :: window_extent,read_extent,load_window_block,read_window_segment,read_words,structure_bytes
    public :: window_group_cursor,load_window_index,check_window_rows,pack_window_directory
    integer, parameter, public :: slot_bits=21,slot_limit=2097151,short_count=2047

    type, public :: reader_storage
        type(memory_object) :: index,rows,payload
    end type

    type :: window_extent
        integer :: rows,records,groups,words
        integer(int64) :: row_offset,directory,payload,after
        logical :: wide
    end type

    ! Serial SCF retains decoded records in their original accumulation order.
    type, public :: resident_window
        type(window_extent) :: extent
        integer, allocatable :: group_index(:), group_length(:), positions(:)
        real(real64), allocatable :: values(:)
    end type

    ! Both the SCF reader and the LBL writer must validate skipped groups too.
    type :: window_group_cursor
        integer :: word=0,slot=0,index=0,length=0,total=0,discovered=0
    contains
        procedure :: advance => advance_group
        procedure :: finish => finish_groups
    end type
contains
    ! Input is a sequence of (slot, length) pairs. Pack in place whenever
    ! the dictionary through this window still fits in the original 21 bits.
    ! A negative fourth header field marks -2*groups literal int32 words.
    subroutine pack_window_directory(words,groups,unique,field)
        integer, intent(inout) :: words(:)
        integer, intent(in) :: groups,unique
        integer, intent(out) :: field
        integer :: i,slot,length
        if (groups<0 .or. groups>unique .or. 2_int64*groups>size(words,kind=int64) .or. &
            2_int64*groups>huge(field)) call fail_file_io("Window directory",0,"Invalid directory dimensions")
        if (unique>slot_limit) then
            field=-2*groups
            return
        end if
        field=0
        do i=1,groups
            slot=words(2*i-1)
            length=words(2*i)
            field=field+1
            if (length<=short_count) then
                words(field)=ior(slot,shiftl(length,slot_bits))
            else
                words(field)=slot
                field=field+1
                words(field)=length
            end if
        end do
    end subroutine

    subroutine advance_group(self,w,b,words,block)
        class(window_group_cursor), intent(inout) :: self
        type(window_extent), intent(in) :: w
        type(angular_sparse_block), intent(in) :: b
        integer, intent(in) :: words(:),block
        integer :: word,previous
        if (self%word>=w%words) call fail_file_io("Window scan",0,"Missing group",block)
        self%word=self%word+1
        word=words(self%word)
        if (w%wide) then
            self%slot=word
            if (self%word>=w%words) call fail_file_io("Window scan",0,"Missing wide count",block)
            self%word=self%word+1
            self%length=words(self%word)
        else
            self%slot=iand(word,slot_limit)
            self%length=shiftr(word,slot_bits)
            if (self%length==0) then
                if (self%word>=w%words) call fail_file_io("Window scan",0,"Missing long count",block)
                self%word=self%word+1
                self%length=words(self%word)
                if (self%length<=short_count) call fail_file_io("Window scan",0,"Bad long count",block)
            end if
        end if
        if (self%slot<1 .or. self%slot>b%group_count) call fail_file_io("Window scan",0,"Invalid slot",block)
        if (self%slot>self%discovered) then
            if (self%slot/=self%discovered+1) call fail_file_io("Window scan",0,"Invalid slot sequence",block)
            self%discovered=self%slot
        end if
        previous=self%index
        self%index=b%canonical_index(self%slot)
        if (self%index<=previous) call fail_file_io("Window scan",0,"Unordered group",block)
        if (self%length<=0 .or. self%length>w%records-self%total) &
            call fail_file_io("Window scan",0,"Invalid group length",block)
        self%total=self%total+self%length
    end subroutine

    subroutine finish_groups(self,w,block)
        class(window_group_cursor), intent(in) :: self
        type(window_extent), intent(in) :: w
        integer, intent(in) :: block
        if (self%word/=w%words .or. self%total/=w%records) call fail_file_io("Window scan",0,"Bad window totals",block)
        if (w%wide.neqv.(self%discovered>slot_limit .and. w%groups>0)) &
            call fail_file_io("Window scan",0,"Invalid directory encoding",block)
    end subroutine

    pure elemental integer(int64) function structure_bytes(h,b) result(bytes)
        type(angular_sparse_header), intent(in) :: h
        type(angular_sparse_block), intent(in) :: b
        integer(int64) :: width
        bytes = b%data_offset-b%sparse_offset
        width = window_width(h)
        if (width>0) then
            ! Full windows have an even row count. Only the last row list can need padding.
            bytes = bytes+checked_align8(4*b%sparse_positions)+16*((b%sparse_positions+width-1)/width)
        end if
    end function

    subroutine read_words(unit,offset,words,block,packed)
        logical, optional, intent(in) :: packed
        integer, intent(in) :: unit,block
        integer(int64), intent(in) :: offset
        integer, intent(out) :: words(:)
        integer :: status,pad(1)
        character(256) :: message
        call read_i32_at(unit,offset,words,status,message)
        if (status/=0) call fail_file_io("Read angular window",status,message,block)
        ! The two dictionary arrays share one aligned extent.
        if (present(packed)) then
            if (packed) return
        end if
        if (mod(size(words),2)==1) then
            call read_i32_at(unit,offset+4*size(words,kind=int64),pad,status,message)
            if (status/=0) call fail_file_io("Read angular padding",status,message,block)
            if (pad(1)/=0) call fail_file_io("Angular window",0,"Invalid word padding",block)
        end if
    end subroutine

    subroutine read_extent(file,b,block,base,offset,w)
        type(angular_sparse_file), intent(in) :: file
        type(angular_sparse_block), intent(in) :: b
        integer, intent(in) :: block,base
        integer(int64), intent(in) :: offset
        type(window_extent), intent(out) :: w
        integer :: fields(4),cap
        integer(int64) :: bytes,tail
        if (offset<0 .or. offset>b%directory_offset-16) call fail_file_io("Window",0,"Missing header",block)
        call read_words(file%unit,offset,fields,block)
        w%rows=fields(1)
        w%records=fields(2)
        w%groups=fields(3)
        ! Widen before negating to reject INT32_MIN even with overflow traps.
        w%wide=fields(4)<0
        if (w%wide) then
            if (b%group_count<=slot_limit .or. -int(fields(4),int64)/=2_int64*w%groups .or. &
                2_int64*w%groups>huge(w%words)) call fail_file_io("Window",0,"Invalid wide directory",block)
            w%words=-fields(4)
        else
            w%words=fields(4)
            if (w%groups>slot_limit) call fail_file_io("Window",0,"Compact group count exceeds slot capacity",block)
        end if
        if (w%rows/=min(int(window_width(file%header),int64),b%sparse_positions-base) .or. w%rows<=0 .or. &
            w%records<0 .or. w%groups<0 .or. w%groups>b%group_count .or. w%groups>w%records .or. &
            ((w%records==0).neqv.(w%groups==0)) .or. w%words<w%groups .or. w%words>2_int64*w%groups) &
            call fail_file_io("Window",0,"Invalid dimensions",block)
        cap=file%header%segment_capacity
        tail=mod(w%records,cap)
        bytes=(w%records/cap)*(checked_align8(3_int64*cap)+8_int64*cap)+checked_align8(3*tail)+8*tail
        bytes=bytes+16+checked_align8(4_int64*w%rows)+checked_align8(4_int64*w%words)
        if (bytes>b%directory_offset-offset) call fail_file_io("Window",0,"Payload out of bounds",block)
        w%row_offset=offset+16
        w%directory=w%row_offset+checked_align8(4_int64*w%rows)
        w%payload=w%directory+checked_align8(4_int64*w%words)
        w%after=offset+bytes
    end subroutine

    ! An LBL import needs only column endpoints and a dictionary. Keep the
    ! row list out of this routine so the parent can be streamed one window at a time.
    subroutine load_window_index(file,b,block,storage)
        type(reader_storage), optional, intent(inout) :: storage
        type(memory_object) :: forward,offsets
        integer(int64) :: bytes
        type(angular_sparse_file), intent(in) :: file
        type(angular_sparse_block), intent(inout) :: b
        integer, intent(in) :: block
        character(:), allocatable :: raw
        character(256) :: message
        integer, allocatable :: slots(:)
        integer :: status,i,c,previous,n,slot,channels
        integer(int64) :: cursor
        channels=file%header%max_multipole_rank+2
        n=int(b%group_count)
        bytes=4*(b%local_columns+1)+8_int64*(channels+1)+8_int64*n
        if (present(storage)) call storage%index%request('reader_index',file%header%rank,block,bytes)
        call forward%request('reader_slots',file%header%rank,block,4_int64*n)
        allocate(b%column_ends(b%local_columns+1), &
            b%channel_offsets(channels+1),b%labels(n),b%canonical_index(n),slots(n),stat=status)
        call forward%acquire(status,promised=4_int64*n)
        if (present(storage)) call storage%index%acquire(status,promised=bytes)
        if (status/=0) call fail_file_io("Window index",status,"Allocation failed",block)
        call read_words(file%unit,b%sparse_offset,b%column_ends,block)
        if (b%column_ends(1)/=0 .or. b%column_ends(b%local_columns+1)/=b%sparse_positions) &
            call fail_file_io("Window index",0,"Invalid column endpoints",block)
        do i=1,int(b%local_columns)
            if (b%column_ends(i+1)<=b%column_ends(i) .or. b%column_ends(i+1)>b%sparse_positions) &
                call fail_file_io("Window index",0,"Invalid column extent",block)
        end do
        cursor=b%directory_offset
        call offsets%request('reader_offsets',file%header%rank,block,8_int64*(channels+1))
        allocate(character(8*(channels+1)) :: raw)
        call offsets%acquire(0,promised=len(raw,kind=int64))
        read(file%unit,pos=cursor+1,iostat=status) raw
        if (status/=0) call fail_file_io("Window index",status,"Missing channel offsets",block)
        call offsets%touch()
        do c=1,channels+1
            b%channel_offsets(c)=get_i64(raw,8*(c-1)+1)
        end do
        if (b%channel_offsets(1)/=0 .or. b%channel_offsets(channels+1)/=n .or. &
            any(b%channel_offsets(2:)<b%channel_offsets(:channels))) &
            call fail_file_io("Window index",0,"Bad channel boundaries",block)
        cursor=cursor+len(raw)
        call read_words(file%unit,cursor,b%labels,block,packed=.true.)
        call read_words(file%unit,cursor+4_int64*n,slots,block,packed=.true.)
        call forward%touch()
        b%canonical_index=0
        do c=1,channels
            previous=0
            do i=int(b%channel_offsets(c))+1,int(b%channel_offsets(c+1))
                slot=slots(i)
                if (slot<1 .or. slot>n) call fail_file_io("Window index",0,"Invalid slot",block)
                if (b%canonical_index(slot)/=0 .or. b%labels(i)<=previous) &
                    call fail_file_io("Window index",0,"Duplicate slot or unordered label",block)
                b%canonical_index(slot)=i
                previous=b%labels(i)
                if (c==1) then
                    call validate_t_label(file%header,previous,message)
                else
                    call validate_v_label(file%header,int(c-2,int64),previous,message)
                end if
                if (message/="") call fail_file_io("Window index",0,message,block)
            end do
        end do
        if (present(storage)) call storage%index%touch()
    end subroutine

    subroutine check_window_rows(h,b,block,base,rows,local,previous)
        type(angular_sparse_header), intent(in) :: h
        type(angular_sparse_block), intent(in) :: b
        integer, intent(in) :: block,base,rows(:)
        integer, intent(inout) :: local,previous
        integer :: i,column
        do i=1,size(rows)
            if (local>b%local_columns) call fail_file_io("Window index",0,"Row beyond last column",block)
            if (rows(i)<=previous) call fail_file_io("Window index",0,"Unordered rows",block)
            previous=rows(i)
            if (base+i==b%column_ends(local+1)) then
                column=h%rank+1+(local-1)*h%rank_count
                if (previous/=column) call fail_file_io("Window index",0,"Missing diagonal",block)
                local=local+1
                previous=0
            end if
        end do
    end subroutine

    subroutine load_window_block(file,b,block,windows,storage)
        type(reader_storage), optional, intent(inout) :: storage
        type(memory_object) :: segment
        type(angular_sparse_file), intent(in) :: file
        type(angular_sparse_block), intent(inout) :: b
        integer, intent(in) :: block
        type(resident_window), allocatable, optional, intent(out) :: windows(:)
        type(window_extent) :: w
        integer :: status,base,local,previous,width,cap,discovered
        integer(int64) :: cursor,total
        character(:), allocatable :: buffer
        call load_window_index(file,b,block,storage)
        if (present(storage)) call storage%rows%request('reader_rows',file%header%rank,block,4*b%sparse_positions)
        allocate(b%row_indices(b%sparse_positions),stat=status)
        if (present(storage)) call storage%rows%acquire(status,promised=4*b%sparse_positions)
        if (status/=0) call fail_file_io("Window index",status,"Cannot allocate row indices",block)
        if (present(windows)) then
            width = window_width(file%header)
            cap = file%header%segment_capacity
            allocate(windows((b%sparse_positions+width-1)/width),stat=status)
            if (status/=0) call fail_file_io("Angular preload",status,"Cannot allocate window table",block)
            if (present(storage)) then
                call storage%payload%request('resident_payload',file%header%rank,block,0_int64)
                call storage%payload%acquire(0)
            end if
            call segment%request('preload_segment',file%header%rank,block,checked_align8(3_int64*cap)+8_int64*cap)
            allocate(character(checked_align8(3_int64*cap)+8_int64*cap) :: buffer,stat=status)
            call segment%acquire(status)
            if (status/=0) call fail_file_io("Angular preload",status,"Cannot allocate segment buffer",block)
            discovered = 0
        end if
        cursor=b%data_offset
        base=0
        total=0
        local=1
        previous=0
        do while (base<b%sparse_positions)
            call read_extent(file,b,block,base,cursor,w)
            associate(rows=>b%row_indices(base+1:base+w%rows))
                call read_words(file%unit,w%row_offset,rows,block)
                call check_window_rows(file%header,b,block,base,rows,local,previous)
            end associate
            if (present(windows)) call load_records(file%unit,b,block,base,w,cap,buffer,discovered, &
                windows(base/width+1),storage,segment)
            base=base+w%rows
            total=total+w%records
            cursor=w%after
        end do
        if (present(storage)) call storage%rows%touch()
        if (cursor/=b%directory_offset .or. total/=b%contribution_count .or. local/=b%local_columns+1) &
            call fail_file_io("Window index",0,"Inconsistent window totals",block)
        if (present(windows)) then
            if (discovered/=b%group_count) call fail_file_io("Angular preload",0,"Incomplete block dictionary",block)
        end if
    end subroutine

    subroutine load_records(unit,b,block,base,w,cap,buffer,discovered,data,storage,segment)
        type(memory_object), intent(inout) :: segment
        type(reader_storage), optional, intent(inout) :: storage
        type(memory_object) :: directory
        integer(int64) :: payload
        integer, intent(in) :: unit,block,base,cap
        type(angular_sparse_block), intent(in) :: b
        type(window_extent), intent(in) :: w
        character(*), intent(inout) :: buffer
        integer, intent(inout) :: discovered
        type(resident_window), intent(out) :: data
        type(window_group_cursor) :: entry
        integer, allocatable :: words(:)
        integer :: status,offset,n,g,previous,p
        integer(int64) :: address,i

        data%extent = w
        payload = 12_int64*w%records+8_int64*w%groups
        if (present(storage)) call storage%payload%extend(payload)
        call directory%request('preload_directory',0,block,4_int64*w%words)
        allocate(words(w%words),data%group_index(w%groups),data%group_length(w%groups), &
            data%positions(w%records),data%values(w%records),stat=status)
        call directory%acquire(status,promised=4_int64*w%words)
        if (present(storage)) call storage%payload%extend(payload,status)
        if (status/=0) call fail_file_io("Angular preload",status,"Insufficient memory for angular coefficients",block)
        call read_words(unit,w%directory,words,block)
        call directory%touch()
        address = w%payload
        offset = 0
        do while (offset<w%records)
            n = min(cap,w%records-offset)
            call read_window_segment(unit,block,address,w%rows,data%positions(offset+1:offset+n), &
                data%values(offset+1:offset+n),buffer)
            if (offset==0) call segment%observe_prefix(checked_align8(3_int64*n)+8_int64*n)
            address = address+checked_align8(3_int64*n)+8_int64*n
            offset = offset+n
        end do
        entry%discovered = discovered
        do g=1,w%groups
            call entry%advance(w,b,words,block)
            data%group_index(g) = entry%index
            data%group_length(g) = entry%length
            previous = 0
            do i=entry%total-entry%length+1_int64,entry%total
                p = data%positions(i)
                if (p<previous) call fail_file_io("Angular preload",0,"Decreasing group position",block)
                if (entry%index<=b%channel_offsets(2)) then
                    if (sparse_is_diagonal_position(b,int(base+p,int64))) &
                        call fail_file_io("Angular preload",0,"Diagonal T entry",block)
                end if
                previous = p
            end do
        end do
        call entry%finish(w,block)
        discovered = entry%discovered
        if (present(storage)) call storage%payload%touch()
    end subroutine

    subroutine read_window_segment(unit,block,offset,rows,positions,values,buffer)
        integer, intent(in) :: unit,block,rows
        integer(int64), intent(in) :: offset
        integer, intent(out) :: positions(:)
        real(real64), intent(out) :: values(:)
        character(*), intent(inout) :: buffer
        integer :: i,j,n,start,status
        n=size(positions)
        start=int(checked_align8(3_int64*n))
        read(unit,pos=offset+1,iostat=status) buffer(:start+8*n)
        if (status/=0) call fail_file_io("Angular window",status,"Truncated segment",block)
        do i=1,n
            j=3*i-2
            positions(i)=1+iachar(buffer(j:j))+256*iachar(buffer(j+1:j+1))+65536*iachar(buffer(j+2:j+2))
            if (little_endian) then
                values(i)=transfer(buffer(start+8*i-7:start+8*i),0.0_real64)
            else
                values(i)=get_f64(buffer,start+8*(i-1)+1)
            end if
            if (positions(i)>rows .or. .not.ieee_is_finite(values(i))) &
                call fail_file_io("Angular window",0,"Invalid local position or coefficient",block)
        end do
        do i=3*n+1,start
            if (iachar(buffer(i:i))/=0) call fail_file_io("Angular window",0,"Invalid position padding",block)
        end do
    end subroutine
end module angular_window_storage
