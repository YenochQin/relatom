! Reserve each diagonal or first retained off-diagonal pair once.
module angular_scratch
    use angular_columns, only: sparse_columns
    use input_error_handling, only: fail_file_io
    implicit none (type, external)
    private
    public :: reserve_position
contains
    subroutine reserve_position(structure, block_index, column, row, position)
        type(sparse_columns), intent(inout) :: structure
        integer, intent(in) :: block_index, column, row
        integer, intent(inout) :: position

        if (position >= huge(0)-1) call fail_file_io("Reserve MCP position",0,"Position exceeds integer range",block_index)
        position = position+1
        call structure%append(column,row,position)
    end subroutine
end module angular_scratch
