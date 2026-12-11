! Convert an integer to text and return the width of the formatted value.
module integer_format
    implicit none (type, external)

    ! Module interface
    private
    public :: format_integer, integer_decimal_text
contains
    subroutine format_integer(integer_value, number_text, text_length)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: error_unit
        implicit none (type, external)

        ! Arguments
        integer,   intent(in)    :: integer_value
        integer,   intent(out)   :: text_length
        character, intent(inout) :: number_text*(*)

        character(len=range(integer_value)+2) :: integer_text

        integer_text = integer_decimal_text(integer_value)
        text_length = len_trim(integer_text)
        if (text_length > len(number_text)) then
            write (error_unit, *) "format_integer: number_text is too short."
            error stop
        end if
        number_text(:text_length) = integer_text(:text_length)
    end subroutine format_integer
    pure function integer_decimal_text(value) result(digits)
        integer, intent(in) :: value
        character(len=range(value)+2) :: digits

        write(digits, "(i0)") value
    end function integer_decimal_text
end module integer_format
