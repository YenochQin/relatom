! Stores switches for writes from the angular, radial, and property routines.
module debug_output_settings
    ! Module dependencies
    implicit none (type, external)

    ! Module interface

    ! Module state
    integer :: angular_debug_unit = -1, trace_rank = 0
    integer :: angular_coefficient_debug_flag = 0
    logical :: angular_debug_flags(5) = .false.
    logical :: general_debug_flags(5) = .false.
    logical :: rmcdhf_debug_flags(30) = .false.
contains

    subroutine ensure_debug_output()
        use input_error_handling, only: open_required_file
        ! Workers and standalone callers can emit traces without a named debug file.
        if (angular_debug_unit == -1) then
            call open_required_file(angular_debug_unit, "fort.99", &
                action="write", status="unknown")
        end if
    end subroutine ensure_debug_output
end module debug_output_settings
