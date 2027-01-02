! Both serial and MPI reports use a single unit for all three columns of each level.
module isotope_mass_shift_report
    use, intrinsic :: iso_fortran_env, only: real64
    use atomic_unit_conversions, only: mass_shift_au_to_hz_u, hz_to_ghz, hz_to_mhz
    implicit none (type, external)
    private
    real(real64), parameter :: sms_mhz_output_limit_hz_u = 1.0e8_real64
    public :: write_mass_shift_row, write_mass_shift_hz_u
contains
    subroutine write_mass_shift_row(unit, leading, total, specific)
        integer, intent(in) :: unit
        real(real64), intent(in) :: leading, total
        logical, intent(in) :: specific

        call write_mass_shift_hz_u(unit, mass_shift_au_to_hz_u([leading, total-leading, total]), specific)
    end subroutine write_mass_shift_row

    subroutine write_mass_shift_hz_u(unit, hz_u, specific)
        integer, intent(in) :: unit
        real(real64), intent(in) :: hz_u(3)
        logical, intent(in) :: specific

        if (specific .and. abs(hz_u(1)) <= sms_mhz_output_limit_hz_u) then
            write (unit,'(20x,3es20.9e3,2x,"(MHz u)")') hz_u*hz_to_mhz
        else
            write (unit,'(20x,3es20.9e3,2x,"(GHz u)")') hz_u*hz_to_ghz
        end if
    end subroutine write_mass_shift_hz_u
end module isotope_mass_shift_report
