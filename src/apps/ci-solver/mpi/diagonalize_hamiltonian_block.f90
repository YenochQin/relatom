module diagonalize_hamiltonian_block_interface
    use iso_fortran_env, only: int64
    use ci_block_solution
    use mpi_state, only: mpi_rank
    use solver_memory, only: eigensolver_plan, direct => ci_direct
    use mpi_solver_memory, only: check_mpi_solver
    use solver_dimensions, only: davidson_options
    use selected_level_indices, only: active_level_count
    implicit none (type, external)
    private
    public :: diagonalize_hamiltonian_block
contains
    subroutine diagonalize_hamiltonian_block(block_two_j_plus_one, block_parity_sign, max_rank_stored_element_count, &
        options, per_rank_matrix_element_limit, block_index)
        integer, intent(out) :: block_two_j_plus_one, block_parity_sign
        integer(int64), intent(in) :: max_rank_stored_element_count
        type(davidson_options), intent(in) :: options
        integer, intent(in) :: per_rank_matrix_element_limit
        integer, optional, intent(in) :: block_index
        type(ci_block) :: b

        call plan_block(b,max_rank_stored_element_count,options,per_rank_matrix_element_limit,block_index)
        call check_mpi_solver(eigensolver_plan(b%n,b%roots,active_level_count,b%storage,b%entries,options, &
            .true.,mpi_rank==0,.false.),b%number)
        call load_block(b)
        if (b%storage==direct) then
            call solve_direct(b)
        else
            call initial_basis(b)
            call solve_iterative(b,options)
        end if
        call select_levels(b,block_two_j_plus_one,block_parity_sign)
    end subroutine
end module diagonalize_hamiltonian_block_interface
