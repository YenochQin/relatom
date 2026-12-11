! Form starting eigenvector estimates using a dense Hamiltonian submatrix.
module initialize_dense_eigenvectors_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: initialize_dense_eigenvectors
contains

    subroutine initialize_dense_eigenvectors (initial_submatrix_limit, csf_count, initial_vector_count, trial_basis, &
        & packed_hamiltonian)

        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64, error_unit

        ! Procedure interfaces
        use blas_lapack_interfaces, only: dcopy, dspevx

        ! Module dependencies
        implicit none (type, external)

        ! Arguments
        integer, intent(in):: initial_submatrix_limit, csf_count, initial_vector_count
        real(real64) :: trial_basis(*), packed_hamiltonian(*)

        ! Local declarations
        integer :: storage_status
        integer :: mpi_rank, mpi_process_count, lapack_status, initialization_status, initial_submatrix_order, &
            & packed_entry_index, computed_eigenvector_count, trial_vector_index
        real(real64), pointer :: packed_submatrix(:), trial_eigenvalues(:), submatrix_eigenvectors(:), real_workspace(:)
        integer, pointer :: integer_workspace(:), failed_eigenvector_indices(:)

        mpi_rank = 0
        mpi_process_count = 1

        initial_submatrix_order = min (initial_submatrix_limit, csf_count)

        allocate(packed_submatrix(initial_submatrix_order*(initial_submatrix_order+1)/2), stat=storage_status)
        if (storage_status /= 0) error stop "initialize_dense_eigenvectors: cannot allocate packed_submatrix"
        packed_submatrix = 0.0_real64

        ! Get the upper left sub-matrix

        do packed_entry_index = 1, (initial_submatrix_order*(initial_submatrix_order+1))/2
            packed_submatrix(packed_entry_index) = packed_hamiltonian(packed_entry_index)
        end do

        allocate(trial_eigenvalues(initial_submatrix_order), stat=storage_status)
        if (storage_status /= 0) error stop "initialize_dense_eigenvectors: cannot allocate trial_eigenvalues"
        allocate(submatrix_eigenvectors(initial_submatrix_order*initial_vector_count), stat=storage_status)
        if (storage_status /= 0) error stop "initialize_dense_eigenvectors: cannot allocate submatrix_eigenvectors"
        allocate(real_workspace(8*initial_submatrix_order), stat=storage_status)
        if (storage_status /= 0) error stop "initialize_dense_eigenvectors: cannot allocate real_workspace"
        allocate(integer_workspace(5*initial_submatrix_order), stat=storage_status)
        if (storage_status /= 0) error stop "initialize_dense_eigenvectors: cannot allocate integer_workspace"
        allocate(failed_eigenvector_indices(initial_submatrix_order), stat=storage_status)
        if (storage_status /= 0) error stop "initialize_dense_eigenvectors: cannot allocate failed_eigenvector_indices"

        ! Diagonalize the leading submatrix for the initial trial vectors.
        call dspevx ("Vectors also","In a range","Upper triangular",      &
            &          initial_submatrix_order,packed_submatrix,-1.0_real64,-1.0_real64,1,initial_vector_count,0.0_real64, &
            &          computed_eigenvector_count,trial_eigenvalues,submatrix_eigenvectors,initial_submatrix_order, &
                & real_workspace,integer_workspace,failed_eigenvector_indices,lapack_status)
        initialization_status = -abs (lapack_status)

        trial_basis(:csf_count*initial_vector_count) = 0.0_real64

        ! Embed the trial vectors in the full CSF basis.

        do trial_vector_index = 1, initial_vector_count
            call dcopy (initial_submatrix_order, &
                & submatrix_eigenvectors(initial_submatrix_order*(trial_vector_index-1)+1:initial_submatrix_order*( &
                & trial_vector_index-1)+(initial_submatrix_order)),1, trial_basis(csf_count*(trial_vector_index-1)+1), 1)
        end do

        call dcopy (initial_vector_count, trial_eigenvalues, 1, trial_basis(initial_vector_count*csf_count+1), 1)

        if (associated(packed_submatrix)) then
            deallocate(packed_submatrix)
        else
            write(error_unit,'(a)') "initialize_dense_eigenvectors: packed_submatrix is not allocated"
        end if
        if (associated(trial_eigenvalues)) then
            deallocate(trial_eigenvalues)
        else
            write(error_unit,'(a)') "initialize_dense_eigenvectors: trial_eigenvalues is not allocated"
        end if
        if (associated(submatrix_eigenvectors)) then
            deallocate(submatrix_eigenvectors)
        else
            write(error_unit,'(a)') "initialize_dense_eigenvectors: submatrix_eigenvectors is not allocated"
        end if
        if (associated(real_workspace)) then
            deallocate(real_workspace)
        else
            write(error_unit,'(a)') "initialize_dense_eigenvectors: real_workspace is not allocated"
        end if
        if (associated(integer_workspace)) then
            deallocate(integer_workspace)
        else
            write(error_unit,'(a)') "initialize_dense_eigenvectors: integer_workspace is not allocated"
        end if
        if (associated(failed_eigenvector_indices)) then
            deallocate(failed_eigenvector_indices)
        else
            write(error_unit,'(a)') "initialize_dense_eigenvectors: failed_eigenvector_indices is not allocated"
        end if

        return
    end subroutine initialize_dense_eigenvectors
end module initialize_dense_eigenvectors_interface
