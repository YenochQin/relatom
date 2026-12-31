module solve_radial_eigenvalue_interface
    use iso_fortran_env, only: real64
    use orbital_binding, only: binding_terms,total_binding
    implicit none (type, external)
    private
    public :: solve_radial_eigenvalue
contains
    real(real64) function solve_radial_eigenvalue(orbital_index,terms)
        integer, intent(in) :: orbital_index
        real(real64), optional, intent(out) :: terms(5)
        real(real64) :: pieces(5)
        call binding_terms(orbital_index,pieces)
        solve_radial_eigenvalue=total_binding(pieces)
        if (present(terms)) terms=pieces
    end function
end module solve_radial_eigenvalue_interface
