module angular_potential_replay
    use potential_channels, only: potential_cursor
    use orbital_potential_terms, only: diagonal_terms, add_groups
    use angular_contractions, only: on_demand,replay_index
    use orbital_csf_basis, only: orbital_count
    use scf_iteration_state, only: y_potential_coefficient_count,exchange_coefficient_count
    implicit none (type, external)
    private
    public :: replay_potential
contains
    subroutine replay_potential(extended_optimal_level,orbital_index,mpi_rank,mpi_process_count)
        logical, intent(in) :: extended_optimal_level
        integer, intent(in) :: orbital_index,mpi_rank,mpi_process_count
        type(potential_cursor) :: cursor
        integer :: diagonal_y,diagonal_x

        call cursor%initialize(orbital_index,extended_optimal_level,on_demand)
        call diagonal_terms(extended_optimal_level,orbital_index,mpi_rank,mpi_process_count,cursor%weight)
        if (cursor%indexed) replay_index%slots(:orbital_count)=0
        diagonal_y=y_potential_coefficient_count
        diagonal_x=exchange_coefficient_count
        call add_groups(cursor,diagonal_y,diagonal_x)
    end subroutine
end module angular_potential_replay
