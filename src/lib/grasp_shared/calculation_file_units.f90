! Fortran unit numbers shared by setup, calculation, and reporting routines in one process.
module calculation_file_units
    implicit none (type, external)

    ! Module state
    ! For the units initialized to -1, that value marks a file that has yet to be assigned.
    integer :: summary_output_unit = -1
    integer :: calculation_log_unit = -1
    integer :: angular_log_unit
    integer :: mixing_input_unit
    integer :: mixing_output_unit
    integer :: hyperfine_output_unit
    integer :: one_body_cache_unit = -1
    integer :: two_body_cache_unit = -1

contains

    subroutine ensure_summary_output()
        use input_error_handling, only: open_required_file
        ! Open the fallback summary when the caller has not assigned a named summary file.
        if (summary_output_unit == -1) then
            call open_required_file(summary_output_unit, "fort.24", &
                action="write", status="unknown")
        end if
    end subroutine ensure_summary_output

    subroutine ensure_calculation_log()
        use input_error_handling, only: open_required_file
        ! Open the fallback log on demand for callers without a named calculation log.
        if (calculation_log_unit == -1) then
            call open_required_file(calculation_log_unit, "fort.734", &
                action="write", status="unknown")
        end if
    end subroutine ensure_calculation_log
end module calculation_file_units
