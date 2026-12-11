module find_integer_extremum_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: find_integer_extremum
contains

    ! Return the maximum for imxmn=1 or the minimum for imxmn=2.
    integer function find_integer_extremum (integer_values, element_count, extremum_mode)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
        implicit none (type, external)

        ! Arguments
        integer , intent(in) :: element_count
        integer , intent(in) :: extremum_mode
        integer , intent(in) :: integer_values(element_count)

        ! Local declarations
        integer :: extremum, debug_flag

        extremum = integer_values(1)
        if (extremum_mode == 1) then
            extremum = max0(maxval(integer_values(2:element_count)),extremum)
        else if (extremum_mode == 2) then
            extremum = min0(minval(integer_values(2:element_count)),extremum)
        else
            write (error_unit, *) " Stop in find_integer_extremum "
            write (error_unit, *) " Expected extremum_mode 1 (maximum) or 2 (minimum), received ", extremum_mode
            stop "find_integer_extremum"
        end if
        find_integer_extremum = extremum
        debug_flag = 0
        if (debug_flag /= 0) write (output_unit, *) " Value returned from find_integer_extremum", find_integer_extremum
        return
    end function find_integer_extremum
end module find_integer_extremum_interface
