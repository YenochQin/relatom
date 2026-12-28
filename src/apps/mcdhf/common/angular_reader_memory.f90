! Memory model for the current ANG-CSFS layout. The formal directory
! follows the payload. Physical file spans include padding, arrays do not.
module angular_reader_memory
    use iso_fortran_env, only: int64
    use angular_solver_input, only: angular_input
    use angular_sparse_storage, only: window_width
    use angular_window_storage, only: structure_bytes
    use memory_budget, only: checked_add,checked_product
    implicit none (type,external)
    private
    public :: reader_layout,measure_reader,reader_arrays

    type :: reader_layout
        integer(int64) :: sparse=0, directory=0, segment=0, encoded=0
        integer(int64) :: arrays=0, decode=0, assembly_work=0, contraction_work=0
    end type
contains
    function measure_reader(block) result(layout)
        integer, intent(in) :: block
        type(reader_layout) :: layout
        integer(int64) :: rows,width,flag

        associate(b=>angular_input%file%blocks(block),h=>angular_input%file%header)
            layout%sparse = structure_bytes(h,b)
            layout%directory = b%block_end-b%directory_offset
            flag=storage_size(.true.)/8
            width=min(int(window_width(h),int64),b%sparse_positions)
            if (allocated(angular_input%resident)) then
                ! Preloaded arrays are already charged. Scans need only sums, flags and a density slice.
                layout%arrays = angular_input%resident_bytes
                layout%assembly_work = (8+flag)*b%group_count
                layout%contraction_work = layout%assembly_work+8*b%group_count+(8+flag)*width
                return
            end if
            rows = checked_product(4_int64,checked_add(b%sparse_positions,1+b%local_columns))
            ! Decoded labels and inverse slots persist. Input slots exist only during decode.
            layout%arrays=rows+layout%directory
            layout%decode=layout%arrays+4*b%group_count+16384+8_int64*(h%max_multipole_rank+3)
            layout%segment=12_int64*h%segment_capacity
            layout%encoded=11_int64*h%segment_capacity+7
            ! Two directory words/key, values, selection flags and one physical segment.
            layout%assembly_work=(16+flag)*b%group_count+layout%segment+layout%encoded+16384
            ! Phase probes may also request absolute sums. Count one density slice.
            layout%contraction_work=layout%assembly_work+8*b%group_count+(8+flag)*width
        end associate
    end function

    ! Only count storage the caller can observe, not the entire file range.
    integer(int64) function reader_arrays() result(bytes)
        bytes = angular_input%resident_bytes
        if (allocated(angular_input%resident) .or. .not.allocated(angular_input%current)) return
        ! A loan changes the allocatable handle, not the reader's charge.
        bytes = angular_input%borrowed_bytes()
        associate(b=>angular_input%current)
            if (allocated(b%row_indices)) bytes = bytes+4*size(b%row_indices,kind=int64)
            if (allocated(b%column_ends)) bytes = bytes+4*size(b%column_ends,kind=int64)
            if (allocated(b%canonical_index)) bytes = bytes+4*size(b%canonical_index,kind=int64)
            if (allocated(b%labels)) bytes = bytes+4*size(b%labels,kind=int64)
            if (allocated(b%channel_offsets)) bytes = bytes+8*size(b%channel_offsets,kind=int64)
        end associate
    end function
end module angular_reader_memory
