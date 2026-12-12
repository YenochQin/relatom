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
        use ci_restart_units, only: restart_matrix_unit
        use rci_matrix_file_position, only: nposition
        use file_positioning, only: position_calculation_file
        use sparse_dot_and_scatter, only: sparse_dot_scatter
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: matrix_order
        integer, intent(in) :: vector_count
        real(real64), intent(in) :: input_vectors(matrix_order, vector_count)
        real(real64), intent(inout) :: output_vectors(matrix_order, vector_count)

        ! Local declarations
        integer :: stored_row_indices(matrix_order)
        integer :: mpi_rank, mpi_process_count, csf_count, file_csf_count, file_first_order_cutoff, file_mpi_rank, &
            & file_mpi_process_count, stored_column_index&
            , stored_entry_count, stored_entry_index, rhs_vector_index
        real(real64) :: stored_column_values(matrix_order)
        real(real64) :: stored_column_energy, output_with_diagonal, off_diagonal_dot_product
        mpi_rank = 0
        mpi_process_count = 1
        csf_count = matrix_order

        ! Zero the result array before accumulating the symmetric product.

        output_vectors = 0.0_real64

        call position_calculation_file (0, restart_matrix_unit, nposition)

        read (restart_matrix_unit) file_csf_count, file_first_order_cutoff, file_mpi_rank, file_mpi_process_count
        if (csf_count/=file_csf_count .or. mpi_rank/=file_mpi_rank .or. file_mpi_process_count/=mpi_process_count) stop &
            "multiply_restart_hamiltonian: restart file CSF count mismatch"

        do stored_column_index = mpi_rank + 1, matrix_order, mpi_process_count
            read (restart_matrix_unit) stored_entry_count, stored_column_energy, (stored_column_values(stored_entry_index), &
                & stored_entry_index=1,stored_entry_count), (stored_row_indices(stored_entry_index),stored_entry_index=1, &
                & stored_entry_count)
            do rhs_vector_index = 1, vector_count
                output_with_diagonal = output_vectors(stored_column_index,rhs_vector_index) + &
                    & (stored_column_values(stored_entry_count)- &
                    & hamiltonian_energy_shift)*input_vectors(stored_column_index,rhs_vector_index)
                call sparse_dot_scatter (int(stored_entry_count,int64) - 1, input_vectors(1,rhs_vector_index), &
                    & output_vectors(1,rhs_vector_index), &
                    & stored_row_indices(1), stored_column_values(1), input_vectors(stored_column_index,rhs_vector_index&
                    ), off_diagonal_dot_product)
                output_vectors(stored_column_index,rhs_vector_index) = output_with_diagonal + off_diagonal_dot_product
            end do
        end do

        return
    end subroutine multiply_restart_hamiltonian
end module multiply_restart_hamiltonian_interface
