! Reserve each diagonal or first retained off-diagonal pair once.
module angular_scratch
    use iso_fortran_env, only: int64
    use angular_columns, only: sparse_columns
    use input_error_handling, only: fail_file_io
    use rangular_profile, only: stage_clock, stage_total, detailed_stage_timing
    implicit none (type, external)
    private
    public :: reserve_position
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
end module angular_scratch
