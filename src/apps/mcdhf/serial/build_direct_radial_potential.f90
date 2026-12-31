module build_direct_radial_potential_interface
    use radial_potential_terms, only: build_direct_field
    implicit none (type, external)
    private
    public :: build_direct_radial_potential
contains
    subroutine build_direct_radial_potential()
        call build_direct_field(1)
    end subroutine
end module build_direct_radial_potential_interface
