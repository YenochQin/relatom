! Reserve each diagonal or first retained off-diagonal pair once.
module angular_scratch
    use iso_fortran_env, only: int64
    use angular_columns, only: sparse_columns
    use input_error_handling, only: fail_file_io
    use mcp_generation_options, only: mcp_temporary_units
    use rangular_profile, only: stage_clock, stage_total, detailed_stage_timing
    implicit none (type, external)
    private
    public :: write_sparse_position, reserve_position
contains
    subroutine reserve_position(structure, block_index, column, row, position, staging)
        type(sparse_columns), intent(inout) :: structure
        integer, intent(in) :: block_index, column, row
        integer, intent(inout) :: position
        type(stage_total), intent(inout) :: staging
        integer(int64) :: started

        if (position >= huge(0)-1) call fail_file_io("Reserve MCP position",0,"Position exceeds integer range",block_index)
        position = position+1
        if (detailed_stage_timing) started = stage_clock()
        call structure%append(column,row,position)
        if (detailed_stage_timing) call staging%add(started)
    end subroutine

    subroutine write_sparse_position(block_index, column, row, position, staging)
        integer, intent(in) :: block_index, column, row, position
        type(stage_total), intent(inout) :: staging

        integer :: status
        integer(int64) :: started
        character(512) :: message

        if (detailed_stage_timing) started = stage_clock()
        write(mcp_temporary_units(30), iostat=status, iomsg=message) column, row, position
        if (status /= 0) call fail_file_io("Writing temporary MCP channel", status, message, block_index)
        if (detailed_stage_timing) call staging%add(started)
    end subroutine write_sparse_position
end module angular_scratch
