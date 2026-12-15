! CI readers enter and leave at the end of the current, complete block.
module rci_matrix_file_position
    use input_error_handling, only: abort_input, fail_input_io
    implicit none (type, external)
    private
    public :: revisit_rci_block
contains
    ! Cross only this rank's rows and the block header. Earlier blocks can
    ! contain large records which must not be skipped by empty-list reads.
    subroutine revisit_rci_block(unit, order, rank, ranks, abort_handler)
        integer, intent(in) :: unit, order, rank, ranks
        procedure(abort_input), optional :: abort_handler
        integer :: rows, record, status

        if (order < 1 .or. rank < 0 .or. rank >= ranks) &
            call fail_input_io(0, unit, "Invalid RCI block dimensions", abort_handler)
        rows = 0
        if (rank < order) rows = 1+(order-1-rank)/ranks
        do record = 0, rows
            backspace(unit, iostat=status)
            if (status /= 0) call fail_input_io(status, unit, "RCI backspace to block header", abort_handler)
        end do
    end subroutine revisit_rci_block
end module rci_matrix_file_position
