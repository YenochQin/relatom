module diagonalize_hamiltonian_block_interface
    use ci_block_solution
    use solver_memory, only: eigensolver_plan, check_serial_solver, ci_direct
    use solver_dimensions, only: davidson_options
    use selected_level_indices, only: active_level_count
    use sparse_hamiltonian_storage, only: stored_matrix_element_count
    use orbital_csf_basis, only: csf_count
    implicit none (type, external)
    private
    public :: diagonalize_hamiltonian_block
contains
    subroutine diagonalize_hamiltonian_block(block_two_j_plus_one, block_parity_sign, options, &
        & in_memory_storage_word_limit,block_index)
        integer, intent(out) :: block_two_j_plus_one
        integer, intent(out) :: block_parity_sign

        type(davidson_options), intent(in) :: options
        integer, intent(in) :: in_memory_storage_word_limit
        integer, optional, intent(in) :: block_index
        type(ci_block) :: b
        integer :: block_number

        block_number = 1
        if (present(block_index)) block_number = block_index
        call plan_block(b,options,in_memory_storage_word_limit)
        call check_serial_solver(eigensolver_plan(csf_count,b%roots,active_level_count,b%choice%storage, &
            stored_matrix_element_count,options,.false.,.true.,.false.),block_number)
        if (csf_count>1) then
            if (b%choice%storage==ci_direct) then
                call load_direct(b)
                call solve_direct(b)
            else
                call load_iterative(b,options)
                call initial_basis(b)
                call solve_iterative(b,options)
            end if
        end if
        call select_levels(b,block_two_j_plus_one,block_parity_sign)
    end subroutine
end module diagonalize_hamiltonian_block_interface
