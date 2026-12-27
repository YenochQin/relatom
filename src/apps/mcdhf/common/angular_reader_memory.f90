! Shadow model for the current ANG-CSFS layout. The formal directory
! follows the payload. Physical file spans include padding, arrays do not.
module angular_reader_memory
    use iso_fortran_env, only: int64
    use angular_solver_input, only: angular_input
    use angular_sparse_storage, only: sparse_segment_length,window_width
    use angular_window_storage, only: structure_bytes
    use memory_budget, only: checked_add,checked_product,invalid
    implicit none (type,external)
    private
    public :: reader_layout,measure_reader,reader_arrays

    type :: reader_layout
        integer(int64) :: sparse=0, directory=0, segment=0, encoded=0
        integer(int64) :: arrays=0, decode=0, assembly_work=0, contraction_work=0
    end type
contains
    ! A block change drops the previous index before decoding the next
    ! one. The previous segment survives until read_values replaces it.
    function measure_reader(block) result(layout)
        integer, intent(in) :: block
        type(reader_layout) :: layout
        integer(int64) :: rows,groups,n,width,flag

        associate(b=>angular_input%file%blocks(block),h=>angular_input%file%header)
            layout%sparse = structure_bytes(h,b)
            layout%directory = b%block_end-b%directory_offset
            rows = checked_product(4_int64,checked_add(b%sparse_positions,1+b%local_columns))
            if (window_width(h)>0) then
                ! Decoded labels and inverse slots persist. Input slots exist only during decode.
                flag=storage_size(.true.)/8
                width=min(int(window_width(h),int64),b%sparse_positions)
                layout%arrays=rows+layout%directory
                layout%decode=layout%arrays+4*b%group_count+16384+8_int64*(h%max_multipole_rank+3)
                layout%segment=12_int64*h%segment_capacity
                layout%encoded=11_int64*h%segment_capacity+7
                ! Two directory words/key, values, seen and selected, and one physical segment.
                layout%assembly_work=(16+2*flag)*b%group_count+layout%segment+layout%encoded+16384
                ! Phase probes may also request absolute sums. Count one density slice.
                layout%contraction_work=layout%assembly_work+8*b%group_count+(8+flag)*width
                return
            end if
            groups = checked_add(checked_product(12_int64,b%group_count),8_int64*(h%max_multipole_rank+4_int64))
            n = min(b%contribution_count,int(h%segment_capacity,int64))
            layout%segment = checked_product(12_int64,n)
            layout%encoded = sparse_segment_length(n)
            layout%arrays = checked_add(rows,groups)
            layout%decode = invalid
            if (min(layout%sparse,layout%directory,rows,groups,layout%arrays,layout%segment,layout%encoded) < 0) return
            if (b%directory_offset < b%data_offset .or. rows > layout%sparse .or. groups > layout%directory) return
            if (checked_add(rows,layout%sparse) < 0 .or. checked_add(layout%arrays,layout%directory) < 0) return
            layout%decode = max(rows+layout%sparse,layout%arrays+layout%directory)
        end associate
    end function

    ! Only count storage the caller can observe, not the entire file range.
    integer(int64) function reader_arrays() result(bytes)
        bytes = 0
        associate(b=>angular_input%current)
            if (allocated(b%row_indices)) bytes = bytes+4*size(b%row_indices,kind=int64)
            if (allocated(b%column_ends)) bytes = bytes+4*size(b%column_ends,kind=int64)
            if (allocated(b%canonical_index)) bytes = bytes+4*size(b%canonical_index,kind=int64)
            if (allocated(b%labels)) bytes = bytes+4*size(b%labels,kind=int64)
            if (allocated(b%channel_offsets)) bytes = bytes+8*size(b%channel_offsets,kind=int64)
            if (allocated(b%group_offsets)) bytes = bytes+8*size(b%group_offsets,kind=int64)
        end associate
    end function
end module angular_reader_memory
