module assemble_hamiltonian_block_interface
    use scf_matrix_diagonal, only: add_diagonal_terms
    use angular_group_operations, only: add_angular_matrix
    use sparse_hamiltonian_storage, only: hamiltonian_values
    use angular_solver_input, only: angular_input
    implicit none (type, external)
    private
    public :: assemble_hamiltonian_block
contains
    subroutine assemble_hamiltonian_block(symmetry_block_index, mpi_rank, mpi_process_count)
        integer, intent(in) :: symmetry_block_index,mpi_rank,mpi_process_count
        call add_diagonal_terms(symmetry_block_index,mpi_rank,mpi_process_count)
        call add_angular_matrix(symmetry_block_index,hamiltonian_values,angular_input%file%header%segment_capacity)
    end subroutine
end module assemble_hamiltonian_block_interface
