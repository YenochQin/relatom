! Form starting eigenvector estimates from the stored sparse Hamiltonian.
module initialize_sparse_eigenvectors_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: initialize_sparse_eigenvectors
contains

    subroutine initialize_sparse_eigenvectors (initial_submatrix_limit, csf_count, mpi_rank, mpi_process_count, &
        initial_vector_count, trial_basis, restart_matrix_unit, hamiltonian_energy_shift, matrix_diagonal)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64, output_unit
        use rci_restart_records, only: read_matrix_header, read_matrix_row
        use sparse_eigensolver_initial_basis, only: solve_serial_packed
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: initial_submatrix_limit, csf_count, mpi_rank, mpi_process_count, initial_vector_count, &
            & restart_matrix_unit
        real(real64), intent(in) :: hamiltonian_energy_shift
        real(real64), intent(out) :: matrix_diagonal(csf_count)
        real(real64), intent(inout):: trial_basis(*)

        ! Local declarations
        integer :: storage_status
        real(real64), allocatable :: packed_submatrix(:), stored_row_values(:)
        integer, allocatable :: stored_partner_indices(:)
        integer :: initial_submatrix_order
        integer :: matrix_row_index, packed_row_offset, stored_entry_count, stored_entry_index
        ! Limit the leading submatrix used to initialize the trial vectors.
        initial_submatrix_order = min (initial_submatrix_limit, csf_count)

        allocate(packed_submatrix((initial_submatrix_order*(initial_submatrix_order+1))/2), stat=storage_status)
        if (storage_status /= 0) error stop "initialize_sparse_eigenvectors: cannot allocate packed_submatrix"
        packed_submatrix = 0.0_real64

        allocate(stored_row_values(csf_count), stat=storage_status)
        if (storage_status /= 0) error stop "initialize_sparse_eigenvectors: cannot allocate stored_row_values"
        allocate(stored_partner_indices(csf_count), stat=storage_status)
        if (storage_status /= 0) error stop "initialize_sparse_eigenvectors: cannot allocate stored_partner_indices"
        call read_matrix_header(restart_matrix_unit, csf_count, mpi_rank, mpi_process_count)
        if (mpi_rank == 0) write (output_unit, "(a)") "Initializing sparse eigenvectors"

        ! Store the lower-triangular rows as upper-triangular columns for LAPACK.

        ! Consume all rows so the next product starts at the end of this block.
        do matrix_row_index = mpi_rank + 1, csf_count, mpi_process_count
            call read_matrix_row(restart_matrix_unit, matrix_row_index, stored_entry_count, &
                stored_row_values, stored_partner_indices)
            stored_row_values(stored_entry_count) = stored_row_values(stored_entry_count) - hamiltonian_energy_shift
            matrix_diagonal(matrix_row_index) = stored_row_values(stored_entry_count)
            if (matrix_row_index > initial_submatrix_order) cycle
            packed_row_offset = (matrix_row_index*(matrix_row_index-1))/2
            do stored_entry_index = 1, stored_entry_count
                packed_submatrix(stored_partner_indices(stored_entry_index) + packed_row_offset) = &
                    & stored_row_values(stored_entry_index)
            end do
        end do

        deallocate(stored_row_values,stored_partner_indices)
        call solve_serial_packed(packed_submatrix,initial_submatrix_order,csf_count,1,initial_vector_count,0.0_real64, &
            trial_basis)
    end subroutine initialize_sparse_eigenvectors
end module initialize_sparse_eigenvectors_interface
