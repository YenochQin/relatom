module orbital_potential_coefficients
    use angular_potential_replay, only: replay_potential
    use angular_contractions, only: prepare_group_table
    use angular_solver_input, only: angular_input
    implicit none (type, external)
    private
    public :: assemble_orbital_potential_coefficients
contains
    subroutine assemble_orbital_potential_coefficients(extended_optimal_level,orbital_index)
        logical, intent(in) :: extended_optimal_level
        integer, intent(in) :: orbital_index

        call prepare_group_table(extended_optimal_level,orbital_index,.true.,angular_input%file%header%segment_capacity)
        call replay_potential(extended_optimal_level,orbital_index,0,1)
    end subroutine
end module orbital_potential_coefficients
