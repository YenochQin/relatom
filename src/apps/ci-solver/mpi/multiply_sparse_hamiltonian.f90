! Apply the stored sparse symmetric Hamiltonian to trial vectors.
module multiply_sparse_hamiltonian_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: multiply_sparse_hamiltonian
contains

    ! Apply the stored lower triangle to every trial vector.
    subroutine multiply_sparse_hamiltonian(matrix_order, vector_count, input_vectors, output_vectors)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64, int64
        use sparse_hamiltonian_storage,          only: hamiltonian_values
        use mpi_state, only: mpi_process_count, mpi_rank

        ! Procedure interfaces
        use reduce_sparse_matrix_product_interface, only: reduce_sparse_matrix_product

        ! Module dependencies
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
        integer :: matrix_row_index, vector_index
        integer(int64) :: first_packed_index, last_packed_index
        real(real64) :: output_with_diagonal, off_diagonal_dot_product

        ! Zero the result array before accumulating the symmetric product.

        value_count = checked_mpi_count(size(output_vectors,kind=mpi_count_kind), "multiply_sparse_hamiltonian")
        output_vectors = 0.0_real64

        first_packed_index = 1
        last_packed_index = 0
        do matrix_row_index = mpi_rank + 1, matrix_order, mpi_process_count
            last_packed_index = last_packed_index + matrix_row_index
            do vector_index = 1, vector_count
                output_with_diagonal = output_vectors(matrix_row_index,vector_index) + &
                    & hamiltonian_values(last_packed_index)*input_vectors(matrix_row_index,vector_index)
                call reduce_sparse_matrix_product (matrix_row_index - 1, input_vectors(1:matrix_order,vector_index), &
                    & output_vectors(1:matrix_order,vector_index), &
                    hamiltonian_values(first_packed_index:last_packed_index), input_vectors(matrix_row_index,vector_index), &
                        & off_diagonal_dot_product)
                output_vectors(matrix_row_index,vector_index) = output_with_diagonal + off_diagonal_dot_product
            end do
            first_packed_index = last_packed_index + 1
        end do

        call allreduce_mpi_real_sum (output_vectors,value_count)

        return
    end subroutine multiply_sparse_hamiltonian
end module multiply_sparse_hamiltonian_interface
