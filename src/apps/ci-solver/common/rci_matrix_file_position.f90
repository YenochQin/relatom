! Each process owns one active CI shard. Assembly and restart scanning visit
! blocks in file order; every solver pass may revisit only the current block.
module rci_matrix_file_position
    use iso_fortran_env, only: int64
    use input_error_handling, only: abort_input, fail_input_io
    implicit none (type, external)
    private
    public :: mark_rci_block, rci_block_start, reset_rci_position

    integer :: active_unit = -1
    integer(int64) :: block_start = 0
contains
    subroutine reset_rci_position()
        active_unit = -1
        block_start = 0
    end subroutine

    subroutine mark_rci_block(unit, abort_handler)
        integer, intent(in) :: unit
        procedure(abort_input), optional :: abort_handler
        integer :: status

        inquire(unit=unit, pos=block_start, iostat=status)
        if (status /= 0) call fail_input_io(status,unit,"RCI locating block header",abort_handler)
        if (block_start < 1) call fail_input_io(0,unit,"Invalid RCI block position",abort_handler)
        active_unit = unit
    end subroutine

    function rci_block_start(unit, abort_handler) result(position)
        integer, intent(in) :: unit
        procedure(abort_input), optional :: abort_handler
        integer(int64) :: position

        if (active_unit /= unit .or. block_start < 1) &
            call fail_input_io(0,unit,"Missing RCI block position",abort_handler)
        position = block_start
    end function
end module rci_matrix_file_position
