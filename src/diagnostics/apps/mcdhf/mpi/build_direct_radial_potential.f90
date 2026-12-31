module build_direct_radial_potential_interface
    use radial_potential_terms, only: build_direct_field
    use mpi_state, only: mpi_process_count
    use list_direct_potential_interface, only: list_direct_potential
    implicit none (type, external)
    private
    public :: build_direct_radial_potential
contains
    subroutine build_direct_radial_potential(orbital_index)
        integer, intent(in) :: orbital_index
        call build_direct_field(mpi_process_count)
        call list_direct_potential(orbital_index)
    end subroutine
end module build_direct_radial_potential_interface
