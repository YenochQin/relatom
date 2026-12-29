program transition_bessel
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use atomic_calculation_state, only: speed_of_light_au, vacuum_speed_of_light_au
    use build_transition_bessel_functions_interface, only: build_transition_bessel_functions
    use debug_output_settings, only: angular_debug_unit, rmcdhf_debug_flags
    use radial_grid_state, only: radial_grid, radial_point_count
    use transition_bessel_workspace, only: values => transition_spherical_bessel_values
    use transition_matrix_workspace, only: transition_multipole_rank, transition_multipole_type
    implicit none (type, external)

    integer :: i, status, headers
    character(160) :: line
    real(real64) :: previous(4,3)

    radial_point_count = 4
    radial_grid(:4) = [0.0_real64, 0.2_real64, 0.8_real64, 0.9_real64]
    vacuum_speed_of_light_au = 1.0_real64
    speed_of_light_au = 1.25_real64
    rmcdhf_debug_flags = .false.

    ! A first magnetic call must neither scale stale columns nor print them.
    values(:4,:) = 7.0_real64
    open(newunit=angular_debug_unit, status="scratch", form="formatted")
    rmcdhf_debug_flags(16) = .true.
    transition_multipole_rank = 2
    transition_multipole_type = 1
    call build_transition_bessel_functions(1.0_real64)
    if (any(abs(values(:4,1:3:2)-7.0_real64) > 0.0_real64)) error stop "M2 touched an inactive column"
    call check_value(values(4,2), 0.050945154668579684_real64*1.25_real64**2, "scaled M2")
    rewind(angular_debug_unit)
    headers = 0
    do
        read(angular_debug_unit, "(a)", iostat=status) line
        if (is_iostat_end(status)) exit
        if (status /= 0) error stop "reading magnetic trace"
        if (index(line,"Bessel function of order") == 0) cycle
        headers = headers + 1
        if (line(len_trim(line):len_trim(line)) /= "2") error stop "wrong magnetic trace order"
    end do
    if (headers /= 1) error stop "magnetic trace column count"
    close(angular_debug_unit)
    angular_debug_unit = -1
    rmcdhf_debug_flags(16) = .false.

    ! Only the final sample leaves the power series. Change its prior contents.
    speed_of_light_au = vacuum_speed_of_light_au
    transition_multipole_rank = 1
    transition_multipole_type = 0
    do i = 1, 2
        call build_transition_bessel_functions(0.5_real64*real(i, real64))
        call build_transition_bessel_functions(1.3_real64)
        call check_value(values(4,1), sin(1.17_real64)/1.17_real64, "E1 final point")
        if (i == 1) then
            previous = values(:4,:)
        else if (any(abs(values(:4,:)-previous) > 0.0_real64)) then
            error stop "E1 retained a previous sample"
        end if
    end do
    if (any(abs(values(1,:)-[1.0_real64,0.0_real64,0.0_real64]) > 0.0_real64)) error stop "E1 origin"

    ! The zero-order sine phase must also hold after an earlier switch.
    radial_grid(3:4) = [2.0_real64, 4.0_real64]
    call build_transition_bessel_functions(1.0_real64)
    previous = values(:4,:)
    call build_transition_bessel_functions(-1.0_real64)
    do i = 3, 4
        call check_value(values(i,1), sin(radial_grid(i))/radial_grid(i), "E1 zero order")
        call check_value(values(i,1), previous(i,1), "E1 even parity")
        call check_value(values(i,2), -previous(i,2), "E1 odd parity")
    end do

    ! Rounded from sqrt(pi/(2*x))*J_(l+1/2)(x) at x=0.9, evaluated at 80 digits.
    radial_grid(3:4) = [0.8_real64, 0.9_real64]
    transition_multipole_rank = 9
    call build_transition_bessel_functions(1.0_real64)
    if (any(abs(values(1,:)) > 0.0_real64)) error stop "E9 origin"
    call check_value(values(4,1), 1.2228277888064617e-8_real64, "j8")
    call check_value(values(4,2), 5.804144829165365e-10_real64, "j9")
    call check_value(values(4,3), 2.491675128448635e-11_real64, "j10")
    transition_multipole_type = 1
    call build_transition_bessel_functions(-1.0_real64)
    call check_value(values(4,2), -5.804144829165365e-10_real64, "M9")
contains
    subroutine check_value(actual, expected, label)
        real(real64), intent(in) :: actual, expected
        character(*), intent(in) :: label

        ! Use the series stopping tolerance, relative even for small j_10.
        if (.not. ieee_is_finite(actual)) error stop label
        if (abs(actual-expected) > 1.0e-5_real64*abs(expected)) error stop label
    end subroutine check_value
end program transition_bessel
