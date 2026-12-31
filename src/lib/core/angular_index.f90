module angular_index
    use angular_sparse_storage, only: angular_sparse_file,angular_sparse_block
    use angular_window_format
    implicit none (type, external)
    private
    public :: window_extent,read_extent,read_window_segment,read_words,structure_bytes
    public :: window_group_cursor,load_window_index,check_window_rows,pack_window_directory,slot_bits,slot_limit,short_count
contains
    subroutine load_window_index(file,b,block)
        type(angular_sparse_file), intent(in) :: file
        type(angular_sparse_block), intent(inout) :: b
        integer, intent(in) :: block
        character(:), allocatable :: raw
        integer, allocatable :: slots(:)
        integer :: status,channels
        channels=file%header%max_multipole_rank+2
        call allocate_index(b,channels,slots,status)
        call read_columns(file,b,block,status)
        allocate(character(8*(channels+1)) :: raw)
        call read_offsets(file,b,block,raw)
        call read_dictionary(file,b,block,raw,slots)
        call check_dictionary(file,b,block,slots)
    end subroutine

end module angular_index
