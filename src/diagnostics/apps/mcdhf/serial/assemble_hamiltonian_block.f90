module assemble_hamiltonian_block_interface
    use scf_matrix_diagonal, only: add_diagonal_terms
    use angular_group_operations, only: add_angular_matrix
    use sparse_hamiltonian_storage, only: hamiltonian_values
    use angular_solver_input, only: angular_input
    use iso_fortran_env, only: real64
    use serial_angular_profile, only: profile_channel
    use solver_profile, only: solver_now, record_solver_stage, solver_profile_enabled
    implicit none (type, external)
    private
    public :: assemble_hamiltonian_block
contains
    subroutine assemble_hamiltonian_block(symmetry_block_index, mpi_rank, mpi_process_count)
        integer, intent(in) :: symmetry_block_index,mpi_rank,mpi_process_count
        real(real64) :: stage_started
        stage_started=solver_now()
        call add_diagonal_terms(symmetry_block_index,mpi_rank,mpi_process_count)
        if (solver_profile_enabled()) call record_solver_stage("matrix_diagonal_terms", symmetry_block_index, 0, 0, &
            solver_now()-stage_started, source="matrix")
        call add_angular_matrix(symmetry_block_index,hamiltonian_values,angular_input%file%header%segment_capacity, &
            solver_now,profile_channel)
    end subroutine
end module assemble_hamiltonian_block_interface
