! Shared binary64 scales. Keep the operation order of the original SETCON and property routines.
module atomic_unit_conversions
    use, intrinsic :: iso_fortran_env, only: real64
    use physical_constants, only: bohr_radius_cm, speed_of_light_cm_per_s, vacuum_speed_of_light_au, &
        electron_charge_esu, electron_mass_g, electron_mass_u, proton_mass_u, reduced_planck_constant_erg_s, &
        rydberg_energy_ev, rydberg_wavenumber_cm
    implicit none (type, external)
    private

    ! Exact decimal unit definitions, rounded once to real64.
    real(real64), parameter, public :: angstrom_per_cm = 1.0e8_real64
    real(real64), parameter, public :: mhz_per_ghz = 1000.0_real64
    real(real64), parameter, public :: hz_to_mhz = 1.0e-6_real64
    real(real64), parameter, public :: hz_to_ghz = 1.0e-9_real64

    ! Energy and frequency per Hartree. Use the laboratory light speed for Hz.
    real(real64), parameter, public :: hartree_to_wavenumber_cm = 2.0_real64*rydberg_wavenumber_cm
    real(real64), parameter, public :: hartree_to_ev = 2.0_real64*rydberg_energy_ev
    real(real64), parameter, public :: hartree_to_hz = hartree_to_wavenumber_cm*speed_of_light_cm_per_s
    real(real64), parameter, public :: hartree_to_mhz = hartree_to_hz*hz_to_mhz

    ! Length, volume and area. Density in a0^-3 is divided by the volume in fm^3.
    real(real64), parameter, public :: femtometer_to_bohr = 1.0e-13_real64/bohr_radius_cm
    real(real64), parameter, public :: bohr_to_fm = 1.0_real64/femtometer_to_bohr
    real(real64), parameter, public :: bohr_volume_fm3 = bohr_to_fm**3.0_real64
    real(real64), parameter, public :: barn_to_bohr_squared = 1.0e-24_real64/bohr_radius_cm**2
    real(real64), parameter, public :: nuclear_magneton_au = electron_mass_u/(2.0_real64*vacuum_speed_of_light_au*proton_mass_u)

    ! CGS expressions for the Einstein coefficients.
    real(real64), parameter, public :: einstein_a_au_to_si = (electron_mass_g/reduced_planck_constant_erg_s)* &
        (electron_charge_esu*electron_charge_esu/reduced_planck_constant_erg_s)**2
    real(real64), parameter, public :: einstein_b_au_to_si = &
        (10.0_real64*bohr_radius_cm**3/reduced_planck_constant_erg_s)*einstein_a_au_to_si

    public :: mass_u_to_electron_masses, mass_shift_au_to_hz_u, nuclear_moment_to_au
contains
    elemental real(real64) function mass_u_to_electron_masses(mass_u)
        real(real64), intent(in) :: mass_u
        mass_u_to_electron_masses = mass_u/electron_mass_u
    end function mass_u_to_electron_masses

    ! Keep the input-dependent products left-associated, including the intermediate wavenumber.
    elemental real(real64) function mass_shift_au_to_hz_u(value)
        real(real64), intent(in) :: value
        mass_shift_au_to_hz_u = ((value*electron_mass_u)*hartree_to_wavenumber_cm)*speed_of_light_cm_per_s
    end function mass_shift_au_to_hz_u

    ! Reduced nuclear dipoles used this order before the final division.
    elemental real(real64) function nuclear_moment_to_au(moment)
        real(real64), intent(in) :: moment
        nuclear_moment_to_au = ((moment*0.5_real64)*electron_mass_u)/(proton_mass_u*vacuum_speed_of_light_au)
    end function nuclear_moment_to_au
end module atomic_unit_conversions
