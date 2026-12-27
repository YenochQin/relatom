! Exercise the production window reader without a solver or any radial data.
program angular_sparse_storage_probe
    use iso_fortran_env, only: int64,real64
    use angular_sparse_storage, only: angular_sparse_file,angular_sparse_block,open_angular_sparse_file, &
        close_angular_sparse_file,sparse_is_diagonal_position,sparse_position_column
    use angular_window_storage, only: window_extent,window_group_cursor,load_window_block,read_extent, &
        read_words,read_window_segment
    use binary_stream_codec, only: checked_add,checked_mul,checked_align8
    implicit none (type, external)
    type(angular_sparse_file) :: file
    character(2048) :: path,message
    integer :: status,number

    call get_command_argument(1,path,status=status)
    if (status /= 0) error stop "missing input"
    call open_angular_sparse_file(trim(path),file,status,message)
    if (status /= 0) error stop trim(message)
    if (command_argument_count()==2) then
        call get_command_argument(2,message)
        if (message/="--large-extents") error stop "unknown option"
        call check_extents()
    else
        do number=1,size(file%blocks)
            call read_block(number)
        end do
    end if
    call close_angular_sparse_file(file,status,message)
    if (status /= 0) error stop trim(message)
contains
    ! A sparse filesystem fixture contains two real headers and one final
    ! segment. Never materialize the skipped payload or block dictionary.
    subroutine check_extents()
        integer(int64), parameter :: limit=huge(0_int64)
        type(window_extent) :: w
        integer(int64) :: cursor
        integer :: positions(1),words(2)
        real(real64) :: values(1)
        character(18) :: buffer

        if (checked_add(limit-1,1_int64)/=limit .or. checked_add(limit,1_int64)/=-1) error stop "addition boundary"
        if (checked_mul(shiftr(limit,1),2_int64)/=limit-1 .or. &
            checked_mul(shiftr(limit,1)+1,2_int64)/=-1) error stop "product boundary"
        if (checked_align8(limit-7)/=limit-7 .or. checked_align8(limit-6)/=-1) error stop "alignment boundary"
        associate(b=>file%blocks(1))
            call read_extent(file,b,1,0,b%data_offset,w)
            if (.not.w%wide .or. w%words/=huge(0)-1 .or. w%after<=huge(0)) error stop "wide extent"
            call read_extent(file,b,1,huge(0)-63,b%directory_offset-288,w)
            call read_words(file%unit,w%directory,words,1)
            if (any(words/=[huge(0)-1,1])) error stop "last dictionary slot"
            cursor=w%payload
            call read_window_segment(file%unit,1,cursor,w%rows,positions,values,buffer)
            if (cursor+16/=b%directory_offset .or. cursor+16/=w%after .or. positions(1)/=62 .or. &
                transfer(values(1),0_int64)/=transfer(-1.25_real64,0_int64)) error stop "last segment"
            print '(4(i0,1x))', b%sparse_positions,b%group_count,b%contribution_count,b%block_end
        end associate
    end subroutine check_extents

    subroutine read_block(block)
        integer, intent(in) :: block
        type(angular_sparse_block) :: b
        type(window_extent) :: w
        type(window_group_cursor) :: entry
        integer, allocatable :: words(:),positions(:)
        real(real64), allocatable :: values(:)
        character(:), allocatable :: buffer
        integer :: cap,base,n,remaining,i,left,previous,discovered,group
        integer(int64) :: cursor,offset,position

        b = file%blocks(block)
        call load_window_block(file,b,block)
        cap = file%header%segment_capacity
        allocate(positions(cap),values(cap),words(2_int64*b%group_count))
        allocate(character(11*cap+7) :: buffer)
        base = 0
        cursor = b%data_offset
        discovered = 0
        do while (base < b%sparse_positions)
            call read_extent(file,b,block,base,cursor,w)
            call read_words(file%unit,w%directory,words(:w%words),block)
            entry = window_group_cursor(discovered=discovered)
            offset = w%payload
            remaining = w%records
            left = 0
            group = 0
            previous = 0
            do while (remaining > 0)
                n = min(cap,remaining)
                call read_window_segment(file%unit,block,offset,w%rows,positions(:n),values(:n),buffer)
                do i=1,n
                    if (left == 0) then
                        call entry%advance(w,b,words,block)
                        left = entry%length
                        previous = 0
                        group = group+1
                    end if
                    position = int(base,int64)+positions(i)
                    if (positions(i) < previous) error stop "decreasing group position"
                    if (sparse_position_column(b,position) < 1) error stop "invalid position"
                    if (entry%index <= b%channel_offsets(2)) then
                        if (sparse_is_diagonal_position(b,position)) error stop "diagonal T"
                    end if
                    write(*,'(i0,3(1x,i0))') block,entry%index,position,transfer(values(i),0_int64)
                    previous = positions(i)
                    left = left-1
                end do
                remaining = remaining-n
                offset = offset+checked_align8(3_int64*n)+8*n
            end do
            call entry%finish(w,block)
            if (left /= 0 .or. group /= w%groups .or. offset /= w%after) error stop "invalid count"
            discovered = entry%discovered
            cursor = w%after
            base = base+w%rows
        end do
        if (discovered /= b%group_count) error stop "incomplete dictionary"
    end subroutine
end program angular_sparse_storage_probe
