! Import a verified V3 LBL prefix without materializing all parent rows or
! contributions. Full windows reference stable slots, never orbital labels.
module angular_window_prefix
    use iso_fortran_env, only: int64,real64
    use angular_sparse_storage, only: angular_sparse_block,window_width,sparse_is_diagonal_position
    use memory_ledger, only: memory_object
    use angular_window_storage, only: reader_storage,window_extent,window_group_cursor,load_window_index,check_window_rows, &
        read_extent,read_words,read_window_segment
    use angular_window_writer, only: window_builder
    use angular_output, only: angular_writer,angular_parent
    use angular_columns, only: sparse_columns
    use angular_storage_check, only: check_storage
    use binary_stream_codec, only: checked_align8
    use binary_stream_writer, only: require_stream
    use input_error_handling, only: fail_file_io
    use rangular_profile, only: stage_clock,record_stage
    implicit none (type,external)
    private
    public :: import_window_prefix
contains
    subroutine import_window_prefix(tiles,output,parent,structure)
        type(window_builder), intent(inout) :: tiles
        type(angular_writer), intent(inout) :: output
        type(angular_parent), intent(in) :: parent
        type(sparse_columns), intent(inout) :: structure
        type(angular_sparse_block) :: b
        type(reader_storage) :: index
        type(memory_object) :: decode,encoded
        type(window_extent) :: w
        integer :: source,block,c,i,n,status,cap,local,previous,base,discovered,keep
        integer(int64) :: cursor,started,scratch,columns
        integer, allocatable :: words(:),positions(:)
        real(real64), allocatable :: values(:)
        character(:), allocatable :: buffer
        logical :: copy

        source=parent%block
        block=tiles%block
        associate(file=>parent%dataset%file,h=>output%header,child=>output%current,out=>output%stream)
            if (source<1 .or. source>size(file%blocks)) call fail_file_io("Window LBL",0,"Invalid source",block)
            b=file%blocks(source)
            cap=h%segment_capacity
            if (window_width(h)==0 .or. h%order_kind/=file%header%order_kind .or. cap/=file%header%segment_capacity .or. &
                h%rank/=file%header%rank .or. h%rank_count/=file%header%rank_count .or. &
                h%interaction_flags/=0 .or. file%header%interaction_flags/=0 .or. &
                child%two_j/=b%two_j .or. child%parity/=b%parity .or. child%csf_count<b%csf_count .or. &
                child%local_columns<b%local_columns .or. structure%count/=0 .or. tiles%unique/=0) &
                call fail_file_io("Window LBL",0,"Incompatible parent block",block)

            ! A rank with no parent columns has no segment to decode. Validate
            ! the sentinel and channel offsets even if this rank stays empty.
            if (b%local_columns==0) then
                call tiles%reserve(4_int64+16_int64*(file%header%max_multipole_rank+3))
                call load_window_index(file,b,source,index)
                return
            end if
            ! The index reader also uses a temporary forward slot table.
            n=int(b%group_count)
            columns=4*(b%local_columns+1)+8_int64*(file%header%max_multipole_rank+3)
            call tiles%reserve(columns+12_int64*n+16384+8_int64*(file%header%max_multipole_rank+3))
            call load_window_index(file,b,source,index)
            structure%ends(:b%local_columns)=b%column_ends(2:)
            ! Labels and inverse slots, directory, decoded and encoded segment,
            ! and the bounded scratch used by the stream codec.
            scratch=columns+16_int64*n+23_int64*cap+7+65536
            call tiles%reserve(scratch+12_int64*n)
            deallocate(tiles%keys,tiles%slots)
            call tiles%dictionary%request('dictionary',h%rank,block,12_int64*n)
            call decode%request('prefix_decode',h%rank,block,8_int64*n+12_int64*cap)
            allocate(tiles%keys(n),tiles%slots(n),words(2_int64*n),positions(cap),values(cap),stat=status)
            call tiles%dictionary%acquire(status,promised=12_int64*n)
            call decode%acquire(status)
            if (status/=0) call fail_file_io("Window LBL",status,"Cannot allocate prefix index",block)
            call encoded%request('prefix_encoded',h%rank,block,checked_align8(3_int64*cap)+8_int64*cap)
            allocate(character(checked_align8(3_int64*cap)+8_int64*cap) :: buffer,stat=status)
            call encoded%acquire(status)
            if (status/=0) call fail_file_io("Window LBL",status,"Cannot allocate segment",block)
            do c=1,size(b%channel_offsets)-1
                do i=int(b%channel_offsets(c))+1,int(b%channel_offsets(c+1))
                    tiles%keys(i)=shiftl(int(c-1,int64),32)+parent%map_label(c+30,b%labels(i))
                end do
            end do
            do i=1,n
                tiles%slots(b%canonical_index(i))=i
            end do

            call tiles%dictionary%touch()
            cursor=b%data_offset
            base=0
            local=1
            previous=0
            discovered=0
            keep=0
            do while (base<b%sparse_positions)
                started=stage_clock()
                call read_extent(file,b,source,base,cursor,w)
                if (w%rows>size(structure%rows)) call fail_file_io("Window LBL",0,"Too many parent rows",block)
                call read_words(file%unit,w%row_offset,structure%rows(:w%rows),source)
                call check_window_rows(file%header,b,source,base,structure%rows(:w%rows),local,previous)
                call read_words(file%unit,w%directory,words(:w%words),source)
                copy=w%rows==window_width(h) .or. b%local_columns==child%local_columns
                if (copy) then
                    call check_storage(output%staging_path,w%after-cursor,0,block)
                    call out%append([w%rows,w%records,w%groups,merge(-w%words,w%words,w%wide)])
                    call out%append(structure%rows(:w%rows))
                    call out%pad_align8()
                    call out%append(words(:w%words))
                    call out%pad_align8()
                else
                    call tiles%grow_input(w%records,scratch)
                    structure%pending=w%rows
                end if
                call transfer_records()
                if (copy) then
                    call require_stream(out)
                    if (out%tell()-child%data_offset/=w%after-b%data_offset) &
                        call fail_file_io("Window LBL",0,"Incorrect copied extent",block)
                    keep=discovered
                    tiles%base=tiles%base+w%rows
                    tiles%directories=tiles%directories+(w%payload-w%directory)
                    tiles%payload=tiles%payload+(w%after-w%payload)
                    child%contribution_count=child%contribution_count+w%records
                    call record_stage("window_prefix_copy",block,started,int(w%records,int64),storage="window")
                else
                    call record_stage("window_prefix_tail",block,started,int(w%records,int64),storage="window")
                end if
                base=base+w%rows
                cursor=w%after
            end do
            if (cursor/=b%directory_offset .or. local/=b%local_columns+1 .or. previous/=0 .or. discovered/=n .or. &
                child%contribution_count+tiles%used/=b%contribution_count .or. tiles%base+structure%pending/=base) &
                call fail_file_io("Window LBL",0,"Incomplete parent prefix",block)
        end associate
        structure%count=base
        structure%completed=int(b%local_columns)
        tiles%retained=b%contribution_count

        ! A new child key can precede a key first encountered in the open
        ! tail. Reassign only those tail slots in the normal stable flush.
        do i=1,n
            if (tiles%slots(i)>keep) cycle
            tiles%unique=tiles%unique+1
            tiles%keys(tiles%unique)=tiles%keys(i)
            tiles%slots(tiles%unique)=tiles%slots(i)
        end do
        call tiles%dictionary%touch(12_int64*tiles%unique)
        call tiles%inputs%touch(20_int64*tiles%used)
        if (tiles%unique/=keep) call fail_file_io("Window LBL",0,"Incorrect retained slots",block)
    contains
        ! A group may span segments, and one segment may serve many groups.
        ! Decode and validate every segment once, including those copied verbatim.
        subroutine transfer_records()
            type(window_group_cursor) :: entry
            integer :: group,used,m,left,first,last,k,prior,bytes,remaining
            integer(int64) :: address,key
            address=w%payload
            entry=window_group_cursor(discovered=discovered)
            remaining=w%records
            m=0
            used=0
            do group=1,w%groups
                call entry%advance(w,b,words,source)
                key=tiles%keys(entry%index)
                left=entry%length
                prior=0
                do while (left>0)
                    if (used==m) then
                        m=min(remaining,cap)
                        bytes=int(checked_align8(3_int64*m))+8*m
                        call read_window_segment(parent%dataset%file%unit,source,address,w%rows,positions(:m), &
                            values(:m),buffer)
                        if (copy) call output%stream%append(buffer(:bytes))
                        address=address+bytes
                        remaining=remaining-m
                        used=0
                    end if
                    first=used+1
                    last=used+min(m-used,left)
                    do k=first,last
                        if (positions(k)<prior) call fail_file_io("Window LBL",0,"Decreasing group position",block)
                        prior=positions(k)
                        if (entry%index<=b%channel_offsets(2)) then
                            if (sparse_is_diagonal_position(b,int(base+prior,int64))) &
                                call fail_file_io("Window LBL",0,"Diagonal T entry",block)
                        end if
                    end do
                    if (.not.copy) call tiles%restore_records(key,positions(first:last),values(first:last))
                    left=left-(last-used)
                    used=last
                end do
            end do
            call entry%finish(w,source)
            if (remaining/=0 .or. used/=m .or. address/=w%after) &
                call fail_file_io("Window LBL",0,"Invalid parent payload",block)
            discovered=entry%discovered
        end subroutine
    end subroutine
end module angular_window_prefix
