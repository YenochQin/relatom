! Apply the Hamiltonian represented by the CI restart records to trial vectors.
module multiply_restart_hamiltonian_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: multiply_restart_hamiltonian
contains

    ! Stream the stored lower triangle from the CI restart file.
    subroutine multiply_restart_hamiltonian(matrix_order, vector_count, input_vectors, output_vectors)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64, int64
        use eigenstate_expansions, only: hamiltonian_energy_shift
        use mpi_state, only: mpi_rank, mpi_process_count
        use mpi_io_errors, only: fail_input_io_mpi
        use ci_restart_rows, only: begin_restart_block, read_restart_column
        use sparse_dot_and_scatter, only: sparse_dot_scatter
        use mpi_f08, only: mpi_count_kind
        use mpi_element_counts, only: checked_mpi_count
        use mpi_utilities, only: allreduce_mpi_real_sum
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: matrix_order
        integer, intent(in) :: vector_count
        real(real64), intent(in) :: input_vectors(matrix_order, vector_count)
        real(real64), intent(inout) :: output_vectors(matrix_order, vector_count)

        ! Local declarations
        integer :: value_count
        integer, allocatable :: stored_row_indices(:)
        integer :: stored_column_index, stored_entry_count, rhs_vector_index, status
        real(real64), allocatable :: stored_column_values(:)
        real(real64) :: output_with_diagonal, off_diagonal_dot_product
        allocate(stored_row_indices(matrix_order), stored_column_values(matrix_order), stat=status)
        if (status /= 0) call fail_input_io_mpi(status, -1, "CI disk product allocation")

        ! Zero the result array before accumulating the symmetric product.

        value_count = checked_mpi_count(size(output_vectors,kind=mpi_count_kind), "multiply_restart_hamiltonian")
        output_vectors = 0.0_real64

        call begin_restart_block(matrix_order)
        do stored_column_index = mpi_rank + 1, matrix_order, mpi_process_count
            call read_restart_column(stored_column_index, stored_entry_count, stored_column_values, stored_row_indices)
            do rhs_vector_index = 1, vector_count
                output_with_diagonal = output_vectors(stored_column_index,rhs_vector_index) + &
                    & (stored_column_values(stored_entry_count)- &
                    & hamiltonian_energy_shift)*input_vectors(stored_column_index,rhs_vector_index)
                call sparse_dot_scatter (int(stored_entry_count,int64) - 1, input_vectors(1:matrix_order,rhs_vector_index), &
                    & output_vectors(1:matrix_order,rhs_vector_index), &
                    & stored_row_indices(1:matrix_order), &
                    stored_column_values(1:matrix_order), input_vectors(stored_column_index,rhs_vector_index), &
                        & off_diagonal_dot_product)
                output_vectors(stored_column_index,rhs_vector_index) = output_with_diagonal + off_diagonal_dot_product
            end do
        end do

        call allreduce_mpi_real_sum (output_vectors, value_count)

        return
    end subroutine multiply_restart_hamiltonian
end module multiply_restart_hamiltonian_interface
