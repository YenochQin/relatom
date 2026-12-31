module build_exchange_radial_potential_interface
    use radial_potential_terms, only: build_exchange_field
    implicit none (type, external)
    private
    public :: build_exchange_radial_potential
contains
    subroutine build_exchange_radial_potential()
        call build_exchange_field(.false.)
    end subroutine
end module build_exchange_radial_potential_interface
