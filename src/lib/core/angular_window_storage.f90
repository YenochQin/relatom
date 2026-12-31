module angular_window_storage
    use angular_sparse_storage, only: angular_sparse_file,angular_sparse_block
    use angular_index
    use angular_preload, only: resident_window, segment_buffer, reserve_rows, decode_block
    use input_error_handling, only: fail_file_io
    implicit none (type, external)
    private
    public :: resident_window, load_window_block
    public :: window_extent,read_extent,read_window_segment,read_words,structure_bytes
    public :: window_group_cursor,load_window_index,check_window_rows,pack_window_directory,slot_bits,slot_limit,short_count
contains
    subroutine load_window_block(file,b,block,windows)
        type(angular_sparse_file), intent(in) :: file
        type(angular_sparse_block), intent(inout) :: b
        integer, intent(in) :: block
        type(resident_window), allocatable, optional, intent(out) :: windows(:)
        type(segment_buffer) :: segment
        integer :: status
        call load_window_index(file,b,block)
        call reserve_rows(b,status)
        if (status/=0) call fail_file_io("Window index",status,"Cannot allocate row indices",block)
        call decode_block(segment,file,b,block,windows)
    end subroutine
end module angular_window_storage
