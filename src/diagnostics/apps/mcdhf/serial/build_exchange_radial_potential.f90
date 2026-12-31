module build_exchange_radial_potential_interface
    use radial_potential_terms, only: build_exchange_field
    use list_exchange_potential_interface, only: list_exchange_potential
    implicit none (type, external)
    private
    public :: build_exchange_radial_potential
contains
    subroutine build_exchange_radial_potential(orbital_index)
        integer, intent(in) :: orbital_index
        call build_exchange_field(.false.)
        call list_exchange_potential(orbital_index)
    end subroutine
end module build_exchange_radial_potential_interface
