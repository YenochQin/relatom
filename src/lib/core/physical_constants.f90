! Initialize physical constants and conversions between atomic and conventional units.
module physical_constants
    use iso_fortran_env, only: real64
    implicit none (type, external)

    ! Module interface
    private
    public :: initialize_physical_constants
    real(real64), parameter, public :: reference_bohr_radius_cm = 0.52917721067e-8_real64
    real(real64), parameter, public :: inverse_fine_structure_constant  = 137.035999139_real64
    real(real64), parameter, public :: reference_speed_of_light_cm_per_s  = 2.99792458e10_real64
    real(real64), parameter, public :: electron_charge_esu   = 4.803204673e-10_real64
    real(real64), parameter, public :: electron_mass_g   = 9.10938356e-28_real64
    real(real64), parameter, public :: reference_electron_mass_u = 5.48579909070e-4_real64
    real(real64), parameter, public :: reference_proton_mass_u = 1.007276466879_real64
    real(real64), parameter, public :: reduced_planck_constant_erg_s = 1.054571800e-27_real64
    real(real64), parameter, public :: rydberg_energy_ev = 13.605693009_real64
    real(real64), parameter, public :: rydberg_wavenumber_cm  = 109737.31568508_real64
contains
    subroutine initialize_physical_constants
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use atomic_calculation_state, only: bohr_radius_cm, einstein_a_au_to_si, einstein_b_au_to_si, electron_mass_u, &
            femtometer_to_bohr, hartree_to_ev, hartree_to_wavenumber_cm, pi, proton_mass_u, speed_of_light_cm_per_s, &
            vacuum_speed_of_light_au
        implicit none (type, external)

        proton_mass_u = reference_proton_mass_u
        bohr_radius_cm = reference_bohr_radius_cm
        vacuum_speed_of_light_au = inverse_fine_structure_constant
        electron_mass_u = reference_electron_mass_u
        hartree_to_wavenumber_cm = 2.0_real64*rydberg_wavenumber_cm
        hartree_to_ev = 2.0_real64*rydberg_energy_ev
        speed_of_light_cm_per_s = reference_speed_of_light_cm_per_s
        einstein_a_au_to_si = (electron_mass_g/reduced_planck_constant_erg_s)*(electron_charge_esu*electron_charge_esu/ &
            & reduced_planck_constant_erg_s)**2
        einstein_b_au_to_si = (10.0_real64*reference_bohr_radius_cm**3/reduced_planck_constant_erg_s)*einstein_a_au_to_si
        femtometer_to_bohr = 1.0e-13_real64/reference_bohr_radius_cm
        pi = 4.0_real64*atan(1.0_real64)
    end subroutine initialize_physical_constants
end module physical_constants
