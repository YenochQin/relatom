module angular_window_storage
    use iso_fortran_env, only: int64, real64
    use memory_ledger, only: memory_object
    use angular_window_format
    use angular_preload, only: resident_window,segment_buffer,reserve_rows,reserve_payload,read_slots,decode_block,decode_window
    use angular_sparse_storage, only: angular_sparse_file, angular_sparse_block
    use binary_stream_codec, only: checked_align8
    use input_error_handling, only: fail_file_io
    implicit none (type, external)
    private
    public :: load_window_block, resident_window
    public :: window_extent,read_extent,read_window_segment,read_words,structure_bytes
    public :: window_group_cursor,load_window_index,check_window_rows,pack_window_directory,slot_bits,slot_limit,short_count
    type, public :: reader_storage
        type(memory_object) :: index,rows,payload
    end type

    type, extends(segment_buffer) :: tracked_segment
        type(memory_object) :: storage
        type(reader_storage), pointer :: owner => null()
        logical :: first_batch
    contains
        procedure :: prepare
        procedure :: load_records
        procedure :: read_batch
    end type
contains
    subroutine load_window_index(file,b,block,storage)
        type(reader_storage), optional, intent(inout) :: storage
        type(memory_object) :: forward,offsets
        integer(int64) :: bytes
        type(angular_sparse_file), intent(in) :: file
        type(angular_sparse_block), intent(inout) :: b
        integer, intent(in) :: block
        character(:), allocatable :: raw
        integer, allocatable :: slots(:)
        integer :: status,channels,n
        channels=file%header%max_multipole_rank+2
        n=int(b%group_count)
        bytes=4*(b%local_columns+1)+8_int64*(channels+1)+8_int64*n
        if (present(storage)) call storage%index%request('reader_index',file%header%rank,block,bytes)
        call forward%request('reader_slots',file%header%rank,block,4_int64*n)
        call allocate_index(b,channels,slots,status)
        call forward%acquire(status,promised=4_int64*n)
        if (present(storage)) call storage%index%acquire(status,promised=bytes)
        call read_columns(file,b,block,status)
        call offsets%request('reader_offsets',file%header%rank,block,8_int64*(channels+1))
        allocate(character(8*(channels+1)) :: raw)
        call offsets%acquire(0,promised=len(raw,kind=int64))
        call read_offsets(file,b,block,raw)
        call offsets%touch()
        call read_dictionary(file,b,block,raw,slots)
        call forward%touch()
        call check_dictionary(file,b,block,slots)
        if (present(storage)) call storage%index%touch()
    end subroutine

    subroutine load_window_block(file,b,block,windows,storage)
        type(reader_storage), target, optional, intent(inout) :: storage
        type(tracked_segment) :: segment
        type(angular_sparse_file), intent(in) :: file
        type(angular_sparse_block), intent(inout) :: b
        integer, intent(in) :: block
        type(resident_window), allocatable, optional, intent(out) :: windows(:)
        integer :: status
        call load_window_index(file,b,block,storage)
        if (present(storage)) call storage%rows%request('reader_rows',file%header%rank,block,4*b%sparse_positions)
        call reserve_rows(b,status)
        if (present(storage)) call storage%rows%acquire(status,promised=4*b%sparse_positions)
        if (status/=0) call fail_file_io("Window index",status,"Cannot allocate row indices",block)
        if (present(storage)) segment%owner=>storage
        call decode_block(segment,file,b,block,windows)
        if (present(storage)) call storage%rows%touch()
    end subroutine

    subroutine prepare(self,capacity,block)
        class(tracked_segment), intent(inout) :: self
        integer(int64), intent(in) :: capacity
        integer, intent(in) :: block
        integer :: status
        if (associated(self%owner)) then
            call self%owner%payload%request('resident_payload',0,block,0_int64)
            call self%owner%payload%acquire(0)
        end if
        call self%storage%request('preload_segment',0,block,capacity)
        allocate(character(capacity) :: self%bytes,stat=status)
        call self%storage%acquire(status)
        if (status/=0) call fail_file_io("Angular preload",status,"Cannot allocate segment buffer",block)
    end subroutine

    subroutine load_records(self,unit,b,block,base,w,cap,discovered,data)
        class(tracked_segment), intent(inout) :: self
        integer, intent(in) :: unit,block,base,cap
        type(angular_sparse_block), intent(in) :: b
        type(window_extent), intent(in) :: w
        integer, intent(inout) :: discovered
        type(resident_window), intent(out) :: data
        type(memory_object) :: directory
        integer(int64) :: payload
        integer, allocatable :: words(:)
        integer :: status
        payload = 12_int64*w%records+8_int64*w%groups
        if (associated(self%owner)) call self%owner%payload%extend(payload)
        call directory%request('preload_directory',0,block,4_int64*w%words)
        call reserve_payload(w,data,words,status)
        call directory%acquire(status,promised=4_int64*w%words)
        if (associated(self%owner)) call self%owner%payload%extend(payload,status)
        call read_slots(unit,w,block,words,status)
        call directory%touch()
        self%first_batch=.true.
        call decode_window(self,unit,b,block,base,w,cap,discovered,data,words)
        if (associated(self%owner)) call self%owner%payload%touch()
    end subroutine

    subroutine read_batch(self,unit,block,address,rows,positions,values)
        class(tracked_segment), intent(inout) :: self
        integer, intent(in) :: unit,block,rows
        integer(int64), intent(in) :: address
        integer, intent(out) :: positions(:)
        real(real64), intent(out) :: values(:)
        integer(int64) :: n
        call self%segment_buffer%read_batch(unit,block,address,rows,positions,values)
        if (.not.self%first_batch) return
        n=size(positions,kind=int64)
        call self%storage%observe_prefix(checked_align8(3*n)+8*n)
        self%first_batch=.false.
    end subroutine
end module angular_window_storage
