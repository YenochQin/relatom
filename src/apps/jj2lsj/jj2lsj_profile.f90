! Collect optional wall-clock timings for the conversion and label-writing stages.
! Call profile_emit from the coordinator thread.
module jj2lsj_profile
    ! Module dependencies
    use iso_fortran_env, only: int64, real64, error_unit
    implicit none (type, external)

    ! Module interface
    private
    public :: profile_start, profile_open, profile_finish, profile_time, profile_emit
    public :: profile_file_size

    ! Module state
    logical :: profiling_enabled = .false.
    integer :: profile_unit
    integer(int64) :: clock_ticks_per_second
    real(real64) :: run_start_seconds
contains
    subroutine profile_start()
        ! Local declarations
        character(len=16) :: profile_setting
        integer :: environment_status
        call get_environment_variable("JJ2LSJ_PROFILE", profile_setting, status=environment_status)
        profiling_enabled = .false.
        if (environment_status == 0) profiling_enabled = trim(profile_setting) == "1"
        if (.not. profiling_enabled) return
        call system_clock(count_rate=clock_ticks_per_second)
        if (clock_ticks_per_second <= 0) error stop "profile_start: wall clock unavailable"
        run_start_seconds = profile_time()
    end subroutine profile_start

    subroutine profile_open(profile_path, opened_path)
        character(*), intent(in) :: profile_path
        character(:), allocatable, intent(out) :: opened_path
        integer :: open_status

        if (.not. profiling_enabled) return
        open(newunit=profile_unit, file=profile_path, status="replace", action="write", iostat=open_status)
        if (open_status /= 0) then
            write(error_unit,"(A)") "Cannot write "//profile_path
            error stop 1
        end if
        write(profile_unit,"(A)") "phase,block,level,items,seconds"
        opened_path = profile_path
    end subroutine profile_open

    function profile_time() result(seconds)
        ! Arguments
        real(real64) :: seconds

        ! Local declarations
        integer(int64) :: clock_tick_count
        seconds = 0.0_real64
        if (.not. profiling_enabled) return
        call system_clock(clock_tick_count)
        seconds = real(clock_tick_count,real64)/real(clock_ticks_per_second,real64)
    end function profile_time

    subroutine profile_emit(phase, started, block, level, items, elapsed)
        ! Arguments
        character(len=*), intent(in) :: phase
        real(real64), intent(in) :: started
        integer, intent(in), optional :: block, level, items
        real(real64), intent(in), optional :: elapsed

        ! Local declarations
        integer :: block_index, level_index, item_count
        real(real64) :: duration_seconds
        if (.not. profiling_enabled) return
        duration_seconds = profile_time()-started
        if (present(elapsed)) duration_seconds = elapsed
        block_index=0; level_index=0; item_count=0
        if (present(block)) block_index=block
        if (present(level)) level_index=level
        if (present(items)) item_count=items
        write(profile_unit,'(A,3(",",I0),",",F18.9)') phase,block_index,level_index,item_count,duration_seconds
        flush(profile_unit)
    end subroutine profile_emit

    subroutine profile_file_size(phase, output_unit)
        ! Arguments
        character(len=*), intent(in) :: phase
        integer, intent(in) :: output_unit

        ! Local declarations
        integer(int64) :: byte_count
        integer :: io_status
        real(real64) :: flush_start
        if (.not. profiling_enabled) return
        flush_start=profile_time()
        flush(output_unit,iostat=io_status)
        if (io_status/=0) error stop "profile_file_size: output flush failed"
        call profile_emit("output_flush",flush_start)
        inquire(unit=output_unit,size=byte_count,iostat=io_status)
        if (io_status/=0 .or. byte_count<0) error stop "profile_file_size: output size unavailable"
        write(profile_unit,'(A,3(",",I0),",",F18.9)') phase,0,0,byte_count,0.0_real64
    end subroutine profile_file_size

    subroutine profile_finish()
        use input_error_handling, only: close_output
        if (.not. profiling_enabled) return
        call profile_emit("total",run_start_seconds)
        call close_output(profile_unit, "JJ2LSJ profile")
        profiling_enabled=.false.
    end subroutine profile_finish
end module jj2lsj_profile
