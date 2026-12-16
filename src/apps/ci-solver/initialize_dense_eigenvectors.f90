! Form starting eigenvector estimates using a dense Hamiltonian submatrix.
module initialize_dense_eigenvectors_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: initialize_dense_eigenvectors
contains

    subroutine initialize_dense_eigenvectors (initial_submatrix_limit, csf_count, initial_vector_count, trial_basis, &
        & packed_hamiltonian)

        use, intrinsic :: iso_fortran_env, only: real64
        use sparse_eigensolver_initial_basis, only: solve_serial_packed
        implicit none (type, external)
        integer, intent(in) :: initial_submatrix_limit, csf_count, initial_vector_count
        real(real64), intent(out) :: trial_basis(*)
        real(real64), intent(in) :: packed_hamiltonian(*)
        real(real64), allocatable :: packed_submatrix(:)
        integer :: order, length, status

        order = min(initial_submatrix_limit,csf_count)
        length = order*(order+1)/2
        allocate(packed_submatrix(length),stat=status)
        if (status /= 0) error stop "initialize_dense_eigenvectors: cannot allocate packed_submatrix"
        packed_submatrix = packed_hamiltonian(:length)
        call solve_serial_packed(packed_submatrix,order,csf_count,1,initial_vector_count,0.0_real64,trial_basis)
    end subroutine initialize_dense_eigenvectors
end module initialize_dense_eigenvectors_interface
