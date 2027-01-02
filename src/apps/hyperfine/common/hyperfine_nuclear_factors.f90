! Convert nuclear moments for the MHz interaction constants and the Hartree matrix elements.
module hyperfine_nuclear_factors
    implicit none (type, external)
    private
    public :: calculate_nuclear_factors
contains
    subroutine calculate_nuclear_factors(magnetic_dipole_mhz_scale, electric_quadrupole_mhz_scale, reduced_nuclear_dipole, &
        & reduced_nuclear_quadrupole)
        use, intrinsic :: iso_fortran_env, only: real64
        use atomic_unit_conversions, only: hartree_to_mhz, barn_to_bohr_squared, nuclear_magneton_au, nuclear_moment_to_au
        use isotope_properties, only: nuclear_spin, nuclear_magnetic_dipole_moment, nuclear_electric_quadrupole_moment
        implicit none (type, external)
        real(real64), intent(out) :: magnetic_dipole_mhz_scale, electric_quadrupole_mhz_scale, reduced_nuclear_dipole, &
            & reduced_nuclear_quadrupole

        magnetic_dipole_mhz_scale = 0.0_real64
        electric_quadrupole_mhz_scale = 0.0_real64
        reduced_nuclear_dipole = 0.0_real64
        reduced_nuclear_quadrupole = 0.0_real64
        ! A spin-zero nucleus has no magnetic dipole or electric quadrupole tensor.
        if (nuclear_spin <= 0.0_real64) then
            if (nuclear_spin < 0.0_real64) error stop "HYPERFINE requires a nonnegative nuclear spin"
            return
        end if

        magnetic_dipole_mhz_scale = hartree_to_mhz*nuclear_magneton_au*nuclear_magnetic_dipole_moment/nuclear_spin
        electric_quadrupole_mhz_scale = hartree_to_mhz*2.0_real64*nuclear_electric_quadrupole_moment*barn_to_bohr_squared
        reduced_nuclear_dipole = nuclear_moment_to_au(sqrt((nuclear_spin + 1.0_real64)/nuclear_spin)* &
            nuclear_magnetic_dipole_moment)
        if (nuclear_spin >= 1.0_real64) then
            reduced_nuclear_quadrupole = sqrt((nuclear_spin + 1.0_real64)*(2.0_real64*nuclear_spin + 3.0_real64)/ &
                ((2.0_real64*nuclear_spin - 1.0_real64)*nuclear_spin))
            reduced_nuclear_quadrupole = &
                & reduced_nuclear_quadrupole*nuclear_electric_quadrupole_moment*0.5_real64*barn_to_bohr_squared
        end if
    end subroutine calculate_nuclear_factors
end module hyperfine_nuclear_factors
