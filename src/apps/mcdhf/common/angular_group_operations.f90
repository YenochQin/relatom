module angular_group_operations
    use iso_fortran_env, only: int64, real64
    use input_error_handling, only: fail_file_io
    use angular_solver_input, only: angular_input
    use angular_window_operations, only: window_result, evaluate_windows
    implicit none (type, external)
    private
    public :: scan_window_block, window_result, add_angular_matrix
contains
    subroutine scan_window_block(block,result,batch,matrix,eol,required,only_channel)
        integer, intent(in) :: block,batch
        type(window_result), intent(out) :: result
        real(real64), optional, intent(inout) :: matrix(:)
        logical, optional, intent(in) :: eol,required(:)
        integer, optional, intent(in) :: only_channel
        if (angular_input%block/=block) call angular_input%select_block(block)
        call evaluate_windows(block,result,batch,matrix,eol,required,only_channel)
    end subroutine

    subroutine add_angular_matrix(block,values,read_capacity)
        integer, intent(in) :: block,read_capacity
        real(real64), intent(inout) :: values(:)
        type(window_result) :: radial_table

        if (angular_input%block /= block .or. size(values,kind=int64) /= angular_input%current%sparse_positions) &
            call fail_file_io("Angular matrix",0,"Wrong block or matrix extent",block)
        call scan_window_block(block,radial_table,read_capacity,matrix=values)
    end subroutine
end module angular_group_operations
