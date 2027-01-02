program relativity_state
    use, intrinsic :: iso_fortran_env, only: real64, int64
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_positive_inf, ieee_quiet_nan
    use, intrinsic :: ieee_exceptions, only: ieee_get_flag, ieee_set_flag, ieee_invalid, ieee_overflow, &
        ieee_underflow, ieee_divide_by_zero
    use physical_constants, only: vacuum_speed_of_light_au
    use relativistic_parameters, only: initialize_relativity, relativity, valid_light_speed
    implicit none (type, external)

    real(real64), parameter :: one = 1.0_real64, small = tiny(one), large = huge(one)
    real(real64), parameter :: limits(*) = [small, sqrt(small), sqrt(large/2), sqrt(large), large/2, one/small]
    integer :: i
    logical :: raised(4)

    if (valid_light_speed(-one) .or. valid_light_speed(0*one)) error stop "nonpositive c"
    if (valid_light_speed(ieee_value(one,ieee_positive_inf))) error stop "infinite c"
    if (valid_light_speed(ieee_value(one,ieee_quiet_nan))) error stop "NaN c"
    call check_normal(vacuum_speed_of_light_au)
    call check_normal(137*one)
    call ieee_set_flag([ieee_invalid,ieee_overflow,ieee_underflow,ieee_divide_by_zero],.false.)
    call check_input(transfer(1_int64,one))
    if (relativity%has_twice .or. relativity%has_inverse .or. relativity%has_square .or. relativity%has_inverse_square .or. &
        relativity%has_twice_square) error stop "subnormal c"
    call check_input(large)
    if (relativity%has_twice .or. relativity%has_inverse .or. relativity%has_square) error stop "huge c"
    do i = 1, size(limits)
        call check_input(transfer(transfer(limits(i),0_int64)-1,one))
        call check_input(limits(i))
        call check_input(transfer(transfer(limits(i),0_int64)+1,one))
    end do
    call ieee_get_flag([ieee_invalid,ieee_overflow,ieee_underflow,ieee_divide_by_zero],raised)
    if (any(raised)) error stop "unrequested derived quantity raised an exception"
    call check_input(small/2)
    if (transfer(relativity%inverse_speed_of_light_au(),0_int64) /= transfer(2/small,0_int64)) error stop "fallback"
    call check_normal(vacuum_speed_of_light_au)
contains
    subroutine check_input(c)
        real(real64), intent(in) :: c

        call initialize_relativity(c)
        if (transfer(relativity%speed_of_light_au,0_int64) /= transfer(c,0_int64)) error stop "raw c"
    end subroutine

    subroutine check_normal(c)
        real(real64), intent(in) :: c
        real(real64) :: q, expected(5), actual(5)

        call check_input(c)
        if (.not. all([relativity%has_inverse,relativity%has_square,relativity%has_inverse_square, &
            relativity%has_twice,relativity%has_twice_square])) error stop "missing coefficient"
        q = one/c
        expected = [q,c*c,q*q,c+c,2.0_real64*c*c]
        actual = [relativity%inverse_speed_of_light_au(), relativity%speed_of_light_squared(), &
            relativity%inverse_speed_of_light_squared(), relativity%twice_speed_of_light(), &
            relativity%twice_speed_of_light_squared()]
        if (any(transfer(actual,[0_int64]) /= transfer(expected,[0_int64]))) error stop "coefficient bits"
    end subroutine
end program relativity_state
