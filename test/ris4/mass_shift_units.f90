program mass_shift_units
    use iso_fortran_env, only: real64
    use isotope_mass_shift_report, only: write_mass_shift_hz_u
    implicit none (type, external)
    real(real64), parameter :: limit = 1.0e8_real64
    integer :: unit, direction

    open(newunit=unit, status="scratch", form="formatted")
    do direction = -1, 1, 2
        call check_row(direction*nearest(limit,-1.0_real64), 2*limit, .true., "(MHz u)")
        call check_row(direction*limit, 2*limit, .true., "(MHz u)")
        call check_row(direction*nearest(limit,1.0_real64), limit/2, .true., "(GHz u)")
        call check_row(direction*limit, 2*limit, .false., "(GHz u)")
    end do
    close(unit)
contains
    subroutine check_row(leading, total, specific, label)
        real(real64), intent(in) :: leading, total
        logical, intent(in) :: specific
        character(*), intent(in) :: label
        real(real64) :: values(3), scale
        character(96) :: actual, expected

        values = [leading, total-leading, total]
        rewind(unit)
        call write_mass_shift_hz_u(unit, values, specific)
        rewind(unit)
        read(unit,'(a)') actual
        scale = merge(1.0e-6_real64, 1.0e-9_real64, label == "(MHz u)")
        write(expected,'(20x,3es20.9e3,2x,a)') values*scale, label
        if (actual /= expected) error stop "mass shift output unit or columns"
    end subroutine check_row
end program mass_shift_units
