module angular_window_operations
    use iso_fortran_env, only: real64
    use angular_window_scan, only: window_result => group_sums, window_scan, walk_windows
    implicit none (type, external)
    private
    public :: window_result, evaluate_windows
contains
    subroutine evaluate_windows(block,result,batch,matrix,eol,required,only_channel)
        integer, intent(in) :: block,batch
        type(window_result), intent(out) :: result
        real(real64), optional, intent(inout) :: matrix(:)
        logical, optional, intent(in) :: eol,required(:)
        integer, optional, intent(in) :: only_channel
        type(window_scan) :: scan

        call walk_windows(scan,block,batch,matrix,eol,required,only_channel)
        call move_alloc(scan%groups%values,result%values)
        call move_alloc(scan%groups%selected,result%selected)
    end subroutine
end module angular_window_operations
