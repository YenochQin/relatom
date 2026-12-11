! Convert twice an angular momentum to integer or numerator/2 text.
module half_integer_format
    implicit none (type, external)

    ! Module interface
    private
    public :: format_half_integer
contains
    subroutine format_half_integer(twice_angular_momentum, angular_momentum_text, text_length)
        ! Module dependencies
        use integer_format, only: integer_decimal_text
        use, intrinsic :: iso_fortran_env, only: error_unit

        implicit none (type, external)

        ! Arguments
        integer,   intent(in)    :: twice_angular_momentum
        integer,   intent(out)   :: text_length
        character, intent(inout) :: angular_momentum_text*(*)

        integer :: numerator
        character(len=range(twice_angular_momentum)+4) :: integer_text

        numerator = twice_angular_momentum
        if (mod(numerator,2) == 0) numerator = numerator/2
        integer_text = integer_decimal_text(numerator)
        if (mod(twice_angular_momentum,2) /= 0) integer_text = trim(integer_text)//"/2"
        text_length = len_trim(integer_text)
        if (text_length > len(angular_momentum_text)) then
            write (error_unit, *) "format_half_integer: number_text is too short."
            error stop
        end if
        angular_momentum_text(:text_length) = integer_text(:text_length)
    end subroutine format_half_integer
end module half_integer_format
