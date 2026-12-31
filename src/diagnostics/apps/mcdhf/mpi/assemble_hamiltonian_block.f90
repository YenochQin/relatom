module assemble_hamiltonian_block_interface
    use scf_matrix_diagonal, only: add_diagonal_terms
    use angular_group_operations, only: add_angular_matrix
    use sparse_hamiltonian_storage, only: hamiltonian_values
    use mpi_io_errors, only: fail_input_io_mpi
    use rmcdhf_mcp_io, only: read_batch_records, mcp_now,profile_channel
    implicit none (type, external)
    private
    public :: assemble_hamiltonian_block
contains
    subroutine assemble_hamiltonian_block(symmetry_block_index, mpi_rank, mpi_process_count, column_ends)
        integer, intent(in) :: symmetry_block_index,mpi_rank,mpi_process_count
        integer, intent(in) :: column_ends(0:)
        if (column_ends(ubound(column_ends,1)) /= size(hamiltonian_values)) &
            call fail_input_io_mpi(0,-1,"Local Hamiltonian extent differs from column ends")
        call add_diagonal_terms(symmetry_block_index,mpi_rank,mpi_process_count)
        call add_angular_matrix(symmetry_block_index,hamiltonian_values,read_batch_records, &
            mcp_now,profile_channel)
    end subroutine
end module assemble_hamiltonian_block_interface
