! Report the elapsed wall-clock time for a serial, OpenMP, or MPI application.
module run_timer
    use, intrinsic :: iso_fortran_env, only: int64, output_unit
    use program_banners, only: startup_description
    implicit none (type, external)

    private
    public :: begin_run_timer, finish_run_timer, write_run_startup, write_timestamp, write_program_banner, write_run_stage
contains
    subroutine write_run_stage(name, log_unit)
        character(*), intent(in) :: name
        integer, optional, intent(in) :: log_unit
        integer :: stage_output_unit

        stage_output_unit = output_unit
        if (present(log_unit)) stage_output_unit = log_unit
        write (stage_output_unit, "(/,3a)") "[", trim(name), "]"
    end subroutine write_run_stage
    subroutine begin_run_timer (start_clock_count, program_name, log_unit, banner, startup, input_files)
        integer(int64), intent(out) :: start_clock_count
        character(len=*), intent(in) :: program_name
        integer, optional, intent(in) :: log_unit
        character(len=*), optional, intent(in) :: banner(:)
        type(startup_description), optional, intent(in) :: startup
        character(len=*), optional, intent(in) :: input_files(:)

        integer :: timing_output_unit

        call system_clock (count=start_clock_count)
        timing_output_unit = output_unit
        if (present(log_unit)) timing_output_unit = log_unit
        call write_run_startup (timing_output_unit, program_name, banner, startup, input_files)
        call write_timestamp (timing_output_unit, "Start Calculation :")
    end subroutine begin_run_timer

    subroutine write_run_startup (unit, program_name, banner, startup, input_files)
        integer, intent(in) :: unit
        character(len=*), intent(in) :: program_name
        character(len=*), optional, intent(in) :: banner(:)
        type(startup_description), optional, intent(in) :: startup
        character(len=*), optional, intent(in) :: input_files(:)

        write (unit, *)
        if (present(banner)) then
            call write_program_banner (unit, banner)
        else
            write (unit, "(a)") trim(program_name)
            if (present(startup)) write (unit, "(a)") ""
        end if
        if (present(startup)) then
            write (unit, "(4x,a,/,a)") trim(startup%title), ""
            write (unit, "(a)") "Input files"
            if (present(input_files)) then
                call write_input_paths (unit, input_files)
            else
                call write_input_paths (unit, startup%inputs)
            end if
            write (unit, "(a)") ""
        end if
    end subroutine write_run_startup

    subroutine write_input_paths (unit, paths)
        integer, intent(in) :: unit
        character(len=*), intent(in) :: paths(:)
        integer :: path_index

        do path_index = 1, size(paths)
            if (len_trim(paths(path_index)) > 0) write (unit, "(2x,a)") trim(paths(path_index))
        end do
    end subroutine write_input_paths

    subroutine write_program_banner (unit, banner)
        integer, intent(in) :: unit
        character(len=*), intent(in) :: banner(:)
        integer :: row_index

        do row_index = 1, size(banner)
            write (unit, "(a)") trim(banner(row_index))
        end do
        write (unit, "(a)") ""
    end subroutine write_program_banner

    subroutine finish_run_timer (start_clock_count, program_name, log_unit)
        integer(int64), intent(in) :: start_clock_count
        character(len=*), intent(in) :: program_name
        integer, optional, intent(in) :: log_unit

        integer :: timing_output_unit
        integer(int64) :: finish_clock_count, ticks_per_second, clock_limit, elapsed_ticks

        call system_clock (finish_clock_count, ticks_per_second, clock_limit)
        timing_output_unit = output_unit
        if (present(log_unit)) timing_output_unit = log_unit
        write (timing_output_unit, *)
        call write_timestamp (timing_output_unit, "Calculation Completed :")
        if (ticks_per_second > 0 .and. start_clock_count >= 0 .and. finish_clock_count >= 0) then
            if (finish_clock_count >= start_clock_count) then
                elapsed_ticks = finish_clock_count - start_clock_count
            else
                elapsed_ticks = (clock_limit - start_clock_count) + finish_clock_count + 1
            end if
            write (timing_output_unit, "(a,i0,a)") "Wall time: ", elapsed_ticks / ticks_per_second, " seconds"
        else
            write (timing_output_unit, "(a)") "Wall time: unavailable"
        end if
        write (timing_output_unit, "(a)") trim(program_name) // ": Execution complete."
    end subroutine finish_run_timer

    subroutine write_timestamp (unit, label)
        integer, intent(in) :: unit
        character(len=*), intent(in) :: label

        character(len=8) :: date_text
        character(len=10) :: time_text
        character(len=5) :: zone_text

        call date_and_time (date_text, time_text, zone_text)
        write (unit, "(*(a))") label, " ", date_text(:4), "-", date_text(5:6), "-", date_text(7:), &
            " ", time_text(:2), ":", time_text(3:4), ":", time_text(5:), " ", trim(zone_text)
    end subroutine write_timestamp
end module run_timer
