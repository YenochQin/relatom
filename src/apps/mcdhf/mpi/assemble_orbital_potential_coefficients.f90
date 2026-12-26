module orbital_potential_coefficients
    use iso_fortran_env, only: real64
    use angular_potential_replay, only: replay_potential
    use mpi_state, only: mpi_rank, mpi_process_count
    use mcp_density_contractions, only: prepare_contractions
    use rmcdhf_mcp_io, only: mcp_now, profile_stage, profile_channel
    implicit none (type, external)
    private
    public :: assemble_orbital_potential_coefficients
contains
    subroutine assemble_orbital_potential_coefficients(extended_optimal_level,orbital_index)
        logical, intent(in) :: extended_optimal_level
        integer, intent(in) :: orbital_index
        real(real64) :: started

        call prepare_contractions(extended_optimal_level,orbital_index)
        started = mcp_now()
        call replay_potential(extended_optimal_level,orbital_index,mpi_rank,mpi_process_count,mcp_now,profile_channel)
        call profile_stage("potential_coefficients",orbital_index,0,started)
    end subroutine
end module orbital_potential_coefficients
