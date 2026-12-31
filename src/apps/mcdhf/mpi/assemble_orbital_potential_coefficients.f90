module orbital_potential_coefficients
    use angular_potential_replay, only: replay_potential
    use mpi_state, only: mpi_rank, mpi_process_count
    use mcp_density_contractions, only: prepare_contractions
    implicit none (type, external)
    private
    public :: assemble_orbital_potential_coefficients
contains
    subroutine assemble_orbital_potential_coefficients(extended_optimal_level,orbital_index)
        logical, intent(in) :: extended_optimal_level
        integer, intent(in) :: orbital_index

        call prepare_contractions(extended_optimal_level,orbital_index)
        call replay_potential(extended_optimal_level,orbital_index,mpi_rank,mpi_process_count)
    end subroutine
end module orbital_potential_coefficients
