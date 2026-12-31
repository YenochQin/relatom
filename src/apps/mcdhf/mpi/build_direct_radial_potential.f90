module build_direct_radial_potential_interface
    use radial_potential_terms, only: build_direct_field
    use mpi_state, only: mpi_process_count
    implicit none (type, external)
    private
    public :: build_direct_radial_potential
contains
    subroutine build_direct_radial_potential()
        call build_direct_field(mpi_process_count)
    end subroutine
end module build_direct_radial_potential_interface
