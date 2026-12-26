module isotope_properties
    ! Module dependencies
    use, intrinsic :: iso_fortran_env, only: real64
    implicit none (type, external)

    ! Module interface
    private :: real64

    ! Nuclear input stores spin in units of hbar, dipole moment in nuclear magnetons,
    ! and quadrupole moment in barns. Hyperfine routines convert the moments when forming factors.
    real(real64) :: nuclear_spin,nuclear_magnetic_dipole_moment,nuclear_electric_quadrupole_moment
end module isotope_properties
