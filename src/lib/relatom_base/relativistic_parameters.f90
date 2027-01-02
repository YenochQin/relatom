! Runtime light speed in atomic units. Only the input value belongs in restart records.
module relativistic_parameters
    use, intrinsic :: iso_fortran_env, only: real64, int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none (type, external)
    private
    public :: initialize_relativity, valid_light_speed

    type, public :: relativistic_parameters_t
        real(real64) :: speed_of_light_au
        logical :: has_inverse, has_square, has_inverse_square, has_twice, has_twice_square
        real(real64), private :: inverse = 0, square = 0, inverse_square = 0, twice = 0, twice_square = 0
    contains
        procedure :: inverse_speed_of_light_au
        procedure :: speed_of_light_squared
        procedure :: inverse_speed_of_light_squared
        procedure :: twice_speed_of_light
        procedure :: twice_speed_of_light_squared
        procedure :: bit_pattern
    end type

    integer(int64), protected, public :: light_speed_generation = 0
    type(relativistic_parameters_t), protected, public :: relativity
contains
    pure logical function valid_light_speed(c)
        real(real64), intent(in) :: c

        valid_light_speed = ieee_is_finite(c)
        if (valid_light_speed) valid_light_speed = c > 0
    end function

    pure logical function safe_square(x)
        real(real64), intent(in) :: x

        ! Binary64 sqrt(huge) is the predecessor of 2**512.
        safe_square = x >= sqrt(tiny(x)) .and. x <= sqrt(huge(x))
    end function

    subroutine initialize_relativity(c)
        real(real64), intent(in) :: c
        type(relativistic_parameters_t) :: next

        if (.not. valid_light_speed(c)) error stop "Light speed must be finite and positive"
        next%speed_of_light_au = c
        ! Cache only safe results. A conservative miss defers the original
        ! expression until a caller actually needs that particular coefficient.
        next%has_inverse = c >= tiny(c) .and. c <= 1.0_real64/tiny(c)
        next%has_inverse_square = .false.
        if (next%has_inverse) then
            next%inverse = 1.0_real64/c
            next%has_inverse_square = safe_square(next%inverse)
            if (next%has_inverse_square) next%inverse_square = next%inverse*next%inverse
        end if
        next%has_square = safe_square(c)
        if (next%has_square) next%square = c*c
        next%has_twice = c >= tiny(c) .and. c <= huge(c)/2
        if (next%has_twice) next%twice = c+c
        next%has_twice_square = next%has_square .and. next%square <= huge(c)/2
        if (next%has_twice_square) next%twice_square = 2.0_real64*c*c
        if (light_speed_generation == huge(light_speed_generation)) error stop "Light speed generation exhausted"
        light_speed_generation = light_speed_generation+1
        relativity = next
    end subroutine

    pure real(real64) function inverse_speed_of_light_au(self) result(value)
        class(relativistic_parameters_t), intent(in) :: self

        value = self%inverse
        if (.not. self%has_inverse) value = 1.0_real64/self%speed_of_light_au
    end function

    pure real(real64) function speed_of_light_squared(self) result(value)
        class(relativistic_parameters_t), intent(in) :: self

        value = self%square
        if (.not. self%has_square) value = self%speed_of_light_au*self%speed_of_light_au
    end function

    pure real(real64) function inverse_speed_of_light_squared(self) result(value)
        class(relativistic_parameters_t), intent(in) :: self
        real(real64) :: q

        value = self%inverse_square
        if (.not. self%has_inverse_square) then
            q = self%inverse_speed_of_light_au()
            value = q*q
        end if
    end function

    pure real(real64) function twice_speed_of_light(self) result(value)
        class(relativistic_parameters_t), intent(in) :: self

        value = self%twice
        if (.not. self%has_twice) value = self%speed_of_light_au+self%speed_of_light_au
    end function

    ! Both orders share the normal-range cache. Near underflow, rounding
    ! c*c before doubling can give a different result from (2*c)*c.
    pure real(real64) function twice_speed_of_light_squared(self,square_first) result(value)
        class(relativistic_parameters_t), intent(in) :: self
        logical, optional, intent(in) :: square_first

        value = self%twice_square
        if (self%has_twice_square) return
        if (present(square_first)) then
            if (square_first) then
                value = self%speed_of_light_squared()
                value = value + value
                return
            end if
        end if
        value = 2.0_real64*self%speed_of_light_au*self%speed_of_light_au
    end function

    ! Compare the stored fields across ranks without evaluating any fallback.
    pure function bit_pattern(self) result(bits)
        class(relativistic_parameters_t), intent(in) :: self
        integer(int64) :: bits(11)

        bits(:6) = transfer([self%speed_of_light_au, self%inverse, self%square, self%inverse_square, &
            self%twice, self%twice_square], [0_int64])
        bits(7:) = merge(1_int64, 0_int64, [self%has_inverse, self%has_square, self%has_inverse_square, &
            self%has_twice, self%has_twice_square])
    end function
end module relativistic_parameters
