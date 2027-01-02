! Reference values retained from GRASP SETCON and the corrected Plan 0042 B0.
! Keep the precision of the input literals, including the magnetic anomaly approximation.
module physical_constants
    use, intrinsic :: iso_fortran_env, only: real64
    implicit none (type, external)
    private

    ! Dimensionless reference values and the vacuum speed in atomic units.
    ! The working speed_of_light_au remains a separate calculation input.
    real(real64), parameter, public :: inverse_fine_structure_constant = 137.035999139_real64
    real(real64), parameter, public :: fine_structure_constant = 1.0_real64/inverse_fine_structure_constant
    real(real64), parameter, public :: vacuum_speed_of_light_au = inverse_fine_structure_constant
    real(real64), parameter, public :: electron_magnetic_anomaly = 0.001160_real64

    ! CGS quantities, masses in u, and Rydberg energy and wavenumber.
    real(real64), parameter, public :: bohr_radius_cm = 0.52917721067e-8_real64
    real(real64), parameter, public :: speed_of_light_cm_per_s = 2.99792458e10_real64
    real(real64), parameter, public :: electron_charge_esu = 4.803204673e-10_real64
    real(real64), parameter, public :: electron_mass_g = 9.10938356e-28_real64
    real(real64), parameter, public :: reduced_planck_constant_erg_s = 1.054571800e-27_real64
    real(real64), parameter, public :: electron_mass_u = 5.48579909070e-4_real64
    real(real64), parameter, public :: proton_mass_u = 1.007276466879_real64
    real(real64), parameter, public :: rydberg_energy_ev = 13.605693009_real64
    real(real64), parameter, public :: rydberg_wavenumber_cm = 109737.31568508_real64

    ! Preserve the former public names without mutable copies.
    real(real64), parameter, public :: reference_bohr_radius_cm = bohr_radius_cm
    real(real64), parameter, public :: reference_speed_of_light_cm_per_s = speed_of_light_cm_per_s
    real(real64), parameter, public :: reference_electron_mass_u = electron_mass_u
    real(real64), parameter, public :: reference_proton_mass_u = proton_mass_u
end module physical_constants
