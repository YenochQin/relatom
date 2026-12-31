! Import a verified V3 LBL prefix without materializing all parent rows or
! contributions. Full windows reference stable slots, never orbital labels.
module angular_prefix_reader
    use iso_fortran_env, only: int64,real64
    use angular_sparse_storage, only: angular_sparse_block,window_width,sparse_is_diagonal_position
    use angular_window_storage, only: window_extent,window_group_cursor,load_window_index,check_window_rows, &
        read_extent,read_words,read_window_segment
    use angular_window_writer, only: window_builder
    use angular_output, only: angular_writer,angular_parent
    use angular_columns, only: sparse_columns
    use angular_storage_check, only: check_storage
    use binary_stream_codec, only: checked_align8
    use binary_stream_writer, only: require_stream
    use input_error_handling, only: fail_file_io
    implicit none (type, external)
    private
    public :: prefix_input, import_prefix, allocate_decode, allocate_encoded, map_keys

    type :: prefix_input
        type(angular_sparse_block) :: b
        type(window_extent) :: w
        integer :: local=1,previous=0,base=0,discovered=0,keep=0
        integer(int64) :: cursor,scratch
        integer, allocatable :: words(:),positions(:)
        real(real64), allocatable :: values(:)
        character(:), allocatable :: buffer
        logical :: copy
    contains
        procedure :: read_index
        procedure :: prepare
        procedure :: transfer_window
    end type
contains
    subroutine read_index(self,parent)
        class(prefix_input), intent(inout) :: self
        type(angular_parent), intent(in) :: parent
        call load_window_index(parent%dataset%file,self%b,parent%block)
    end subroutine

    subroutine import_prefix(self,tiles,output,parent,structure)
        class(prefix_input), intent(inout) :: self
        type(window_builder), intent(inout) :: tiles
        type(angular_writer), intent(inout) :: output
        type(angular_parent), intent(in) :: parent
        type(sparse_columns), intent(inout) :: structure
        integer :: source,block,i,n,cap
        integer(int64) :: columns

        associate(b=>self%b,cursor=>self%cursor,base=>self%base,keep=>self%keep)
            source=parent%block
            block=tiles%block
            associate(file=>parent%dataset%file,h=>output%header,child=>output%current)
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
                    call self%read_index(parent)
                    return
                end if
                ! The index reader also uses a temporary forward slot table.
                n=int(b%group_count)
                columns=4*(b%local_columns+1)+8_int64*(file%header%max_multipole_rank+3)
                call tiles%reserve(columns+12_int64*n+16384+8_int64*(file%header%max_multipole_rank+3))
                call self%read_index(parent)
                structure%ends(:b%local_columns)=b%column_ends(2:)
                ! Labels and inverse slots, directory, decoded and encoded segment,
                ! and the bounded scratch used by the stream codec.
                self%scratch=columns+16_int64*n+23_int64*cap+7+65536
                call tiles%reserve(self%scratch+12_int64*n)
                deallocate(tiles%keys,tiles%slots)
                call self%prepare(tiles,parent,cap)
                cursor=b%data_offset
                do while (base<b%sparse_positions)
                    call self%transfer_window(tiles,output,parent,structure)
                    base=base+self%w%rows
                    cursor=self%w%after
                end do
                if (cursor/=b%directory_offset .or. self%local/=b%local_columns+1 .or. self%previous/=0 .or. &
                    self%discovered/=n .or. &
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
            if (tiles%unique/=keep) call fail_file_io("Window LBL",0,"Incorrect retained slots",block)
        end associate
    end subroutine

    subroutine prepare(self,tiles,parent,cap)
        class(prefix_input), intent(inout) :: self
        type(window_builder), intent(inout) :: tiles
        type(angular_parent), intent(in) :: parent
        integer, intent(in) :: cap
        integer :: status
        call allocate_decode(self,tiles,cap,status)
        call allocate_encoded(self,cap,tiles%block,status)
        call map_keys(self,tiles,parent,status)
    end subroutine

    subroutine allocate_decode(self,tiles,cap,status)
        class(prefix_input), intent(inout) :: self
        type(window_builder), intent(inout) :: tiles
        integer, intent(in) :: cap
        integer, intent(out) :: status
        integer :: n
        n=int(self%b%group_count)
        allocate(tiles%keys(n),tiles%slots(n),self%words(2_int64*n),self%positions(cap),self%values(cap),stat=status)
    end subroutine

    subroutine allocate_encoded(self,cap,block,status)
        class(prefix_input), intent(inout) :: self
        integer, intent(in) :: cap,block
        integer, intent(inout) :: status
        if (status/=0) call fail_file_io("Window LBL",status,"Cannot allocate prefix index",block)
        allocate(character(checked_align8(3_int64*cap)+8_int64*cap) :: self%buffer,stat=status)
    end subroutine

    subroutine map_keys(self,tiles,parent,status)
        class(prefix_input), intent(in) :: self
        type(window_builder), intent(inout) :: tiles
        type(angular_parent), intent(in) :: parent
        integer, intent(in) :: status
        integer :: c,i
        if (status/=0) call fail_file_io("Window LBL",status,"Cannot allocate segment",tiles%block)
        associate(b=>self%b)
            do c=1,size(b%channel_offsets)-1
                do i=int(b%channel_offsets(c))+1,int(b%channel_offsets(c+1))
                    tiles%keys(i)=shiftl(int(c-1,int64),32)+parent%map_label(c+30,b%labels(i))
                end do
            end do
            do i=1,int(b%group_count)
                tiles%slots(b%canonical_index(i))=i
            end do

        end associate
    end subroutine

    subroutine transfer_window(self,tiles,output,parent,structure)
        class(prefix_input), intent(inout) :: self
        type(window_builder), intent(inout) :: tiles
        type(angular_writer), intent(inout) :: output
        type(angular_parent), intent(in) :: parent
        type(sparse_columns), intent(inout) :: structure
        integer :: block,source,cap
        block=tiles%block
        source=parent%block
        cap=output%header%segment_capacity
        associate(file=>parent%dataset%file,h=>output%header,child=>output%current,out=>output%stream, &
            b=>self%b,w=>self%w,local=>self%local,previous=>self%previous,base=>self%base,cursor=>self%cursor, &
            copy=>self%copy,words=>self%words)
            call read_extent(file,b,source,base,cursor,w)
            if (w%rows>size(structure%rows)) call fail_file_io("Window LBL",0,"Too many parent rows",block)
            call read_words(file%unit,w%row_offset,structure%rows(:w%rows),source)
            call check_window_rows(file%header,b,source,base,structure%rows(:w%rows),local,previous)
            call read_words(file%unit,w%directory,words(:w%words),source)
            copy=w%rows==window_width(h) .or. b%local_columns==child%local_columns
            if (copy) then
                call check_storage(output%staging_path,w%after-cursor,block)
                call out%append([w%rows,w%records,w%groups,merge(-w%words,w%words,w%wide)])
                call out%append(structure%rows(:w%rows))
                call out%pad_align8()
                call out%append(words(:w%words))
                call out%pad_align8()
            else
                call tiles%grow_input(w%records,self%scratch)
                structure%pending=w%rows
            end if
            call transfer_records()
            if (copy) then
                call require_stream(out)
                if (out%tell()-child%data_offset/=w%after-b%data_offset) &
                    call fail_file_io("Window LBL",0,"Incorrect copied extent",block)
                self%keep=self%discovered
                tiles%base=tiles%base+w%rows
                child%contribution_count=child%contribution_count+w%records
            end if
        end associate
    contains
        ! A group may span segments, and one segment may serve many groups.
        ! Decode and validate every segment once, including those copied verbatim.
        subroutine transfer_records()
            type(window_group_cursor) :: entry
            integer :: group,used,m,left,first,last,k,prior,bytes,remaining
            integer(int64) :: address,key
            associate(w=>self%w,b=>self%b,words=>self%words,buffer=>self%buffer,positions=>self%positions, &
                values=>self%values,copy=>self%copy,discovered=>self%discovered,base=>self%base)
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
                            call read_window_segment(parent%dataset%file%unit,source,address,w%rows, &
                                positions(:m),values(:m),buffer)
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
            end associate
        end subroutine
    end subroutine
end module angular_prefix_reader
