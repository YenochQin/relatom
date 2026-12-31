! Read each tagged window once, including rows and the packed dictionary.
module angular_preload
    use iso_fortran_env, only: int64, real64
    use angular_window_format
    use angular_sparse_storage, only: angular_sparse_file, angular_sparse_block, window_width, sparse_is_diagonal_position
    use binary_stream_codec, only: checked_align8
    use input_error_handling, only: fail_file_io
    implicit none (type, external)
    private
    public :: decode_block, decode_window, reserve_rows, reserve_payload, read_slots
    ! Serial SCF retains decoded records in their original accumulation order.
    type, public :: resident_window
        type(window_extent) :: extent
        integer, allocatable :: group_index(:), group_length(:), positions(:)
        real(real64), allocatable :: values(:)
    end type

    type, public :: segment_buffer
        character(:), allocatable :: bytes
    contains
        procedure :: prepare
        procedure :: load_records
        procedure :: read_batch
    end type
contains
    subroutine reserve_rows(b,status)
        type(angular_sparse_block), intent(inout) :: b
        integer, intent(out) :: status
        allocate(b%row_indices(b%sparse_positions),stat=status)
    end subroutine

    subroutine prepare(self,capacity,block)
        class(segment_buffer), intent(inout) :: self
        integer(int64), intent(in) :: capacity
        integer, intent(in) :: block
        integer :: status
        allocate(character(capacity) :: self%bytes,stat=status)
        if (status/=0) call fail_file_io("Angular preload",status,"Cannot allocate segment buffer",block)
    end subroutine

    subroutine decode_block(segment,file,b,block,windows)
        class(segment_buffer), intent(inout) :: segment
        type(angular_sparse_file), intent(in) :: file
        type(angular_sparse_block), intent(inout) :: b
        integer, intent(in) :: block
        type(resident_window), allocatable, optional, intent(out) :: windows(:)
        type(window_extent) :: w
        integer :: status,base,local,previous,width,cap,discovered
        integer(int64) :: cursor,total
        width = window_width(file%header)
        cap = file%header%segment_capacity
        discovered = 0
        if (present(windows)) then
            allocate(windows((b%sparse_positions+width-1)/width),stat=status)
            if (status/=0) call fail_file_io("Angular preload",status,"Cannot allocate window table",block)
            call segment%prepare(checked_align8(3_int64*cap)+8_int64*cap,block)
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
            if (present(windows)) call segment%load_records(file%unit,b,block,base,w,cap,discovered, &
                windows(base/width+1))
            base=base+w%rows
            total=total+w%records
            cursor=w%after
        end do
        if (cursor/=b%directory_offset .or. total/=b%contribution_count .or. local/=b%local_columns+1) &
            call fail_file_io("Window index",0,"Inconsistent window totals",block)
        if (present(windows)) then
            if (discovered/=b%group_count) call fail_file_io("Angular preload",0,"Incomplete block dictionary",block)
        end if
    end subroutine

    subroutine reserve_payload(w,data,words,status)
        type(window_extent), intent(in) :: w
        type(resident_window), intent(out) :: data
        integer, allocatable, intent(out) :: words(:)
        integer, intent(out) :: status
        data%extent = w
        allocate(words(w%words),data%group_index(w%groups),data%group_length(w%groups), &
            data%positions(w%records),data%values(w%records),stat=status)
    end subroutine

    subroutine read_slots(unit,w,block,words,status)
        integer, intent(in) :: unit,block,status
        type(window_extent), intent(in) :: w
        integer, intent(out) :: words(:)
        if (status/=0) call fail_file_io("Angular preload",status,"Insufficient memory for angular coefficients",block)
        call read_words(unit,w%directory,words,block)
    end subroutine

    subroutine read_batch(self,unit,block,address,rows,positions,values)
        class(segment_buffer), intent(inout) :: self
        integer, intent(in) :: unit,block,rows
        integer(int64), intent(in) :: address
        integer, intent(out) :: positions(:)
        real(real64), intent(out) :: values(:)
        call read_window_segment(unit,block,address,rows,positions,values,self%bytes)
    end subroutine

    subroutine load_records(self,unit,b,block,base,w,cap,discovered,data)
        class(segment_buffer), intent(inout) :: self
        integer, intent(in) :: unit,block,base,cap
        type(angular_sparse_block), intent(in) :: b
        type(window_extent), intent(in) :: w
        integer, intent(inout) :: discovered
        type(resident_window), intent(out) :: data
        integer, allocatable :: words(:)
        integer :: status
        call reserve_payload(w,data,words,status)
        call read_slots(unit,w,block,words,status)
        call decode_window(self,unit,b,block,base,w,cap,discovered,data,words)
    end subroutine

    subroutine decode_window(segment,unit,b,block,base,w,cap,discovered,data,words)
        class(segment_buffer), intent(inout) :: segment
        integer, intent(in) :: unit,block,base,cap,words(:)
        type(angular_sparse_block), intent(in) :: b
        type(window_extent), intent(in) :: w
        integer, intent(inout) :: discovered
        type(resident_window), intent(inout) :: data
        type(window_group_cursor) :: entry
        integer :: offset,n,g,previous,p
        integer(int64) :: address,i
        address = w%payload
        offset = 0
        do while (offset<w%records)
            n = min(cap,w%records-offset)
            call segment%read_batch(unit,block,address,w%rows,data%positions(offset+1:offset+n), &
                data%values(offset+1:offset+n))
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
    end subroutine
end module angular_preload
