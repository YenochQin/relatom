! Compile the unmodified production MATRIX body; only assembly and eigensolution
! use test doubles. BLAS is the linked real library.
module ci_fixture
    use eigenstate_expansions, only: csf_mixing_coefficients, shifted_eigenvalues
    implicit none (type, external)
    private
    public :: shifted_eigenvalues, csf_mixing_coefficients, solves, eigenpairs, fixture_mode
    character(len=16) :: fixture_mode
    integer :: solves = 0
contains
    subroutine eigenpairs()
        use, intrinsic :: iso_fortran_env, only: real64
        solves = solves + 1
        shifted_eigenvalues = [-2.0_real64, -1.0_real64]
        if (solves == 1 .or. fixture_mode == "damping" .or. fixture_mode == "identity") then
            csf_mixing_coefficients(3:6) = [1.0_real64, 0.0_real64, 0.0_real64, 1.0_real64]
        else if (fixture_mode == "crossing") then
            ! Energy ordering switches between two diagonal Hamiltonians.
            csf_mixing_coefficients(3:6) = [0.0_real64, 1.0_real64, 1.0_real64, 0.0_real64]
        else
            csf_mixing_coefficients(3:6) = [0.6_real64, 0.8_real64, -0.8_real64, 0.6_real64]
        end if
    end subroutine eigenpairs
end module ci_fixture

! Supply module-level substitutes without linking the corresponding app implementations.
#ifdef CI_MPI
module diagonalize_hamiltonian_block_mpi_interface
#else
module diagonalize_hamiltonian_block_interface
#endif
    implicit none (type, external)
    private
#ifdef CI_MPI
    public :: diagonalize_hamiltonian_block_mpi
#else
    public :: diagonalize_hamiltonian_block
#endif
contains
#ifdef CI_MPI
    subroutine diagonalize_hamiltonian_block_mpi(dvdfirst, print_details, symmetry_block_index, &
        ncfpat, ncminpat, nevecpat, total_csf_count, options, validated_warm)
#else
    subroutine diagonalize_hamiltonian_block(dvdfirst, print_details, symmetry_block_index, &
        ncfpat, ncminpat, nevecpat, total_csf_count, options, validated_warm)
#endif
        use solver_dimensions, only: davidson_options
        use ci_fixture, only: eigenpairs
        implicit none (type, external)
        type(davidson_options), intent(in) :: options
        logical, optional, intent(in) :: validated_warm
        logical, intent(in) :: dvdfirst
        logical :: print_details
        integer, intent(in) :: symmetry_block_index, ncfpat, ncminpat, nevecpat
        integer :: total_csf_count
        if (symmetry_block_index /= 1 .or. nevecpat /= 2 .or. total_csf_count /= 2) error stop "eigensolver seam arguments"
        if (options%extra_subspace_columns /= 80) error stop "wrong Davidson profile"
        call eigenpairs()
#ifdef CI_MPI
    end subroutine diagonalize_hamiltonian_block_mpi
end module diagonalize_hamiltonian_block_mpi_interface
#else
    end subroutine diagonalize_hamiltonian_block
end module diagonalize_hamiltonian_block_interface
#endif

module assemble_hamiltonian_block_interface
    implicit none (type, external)
    private
    public :: assemble_hamiltonian_block
contains
#ifdef CI_MPI
    subroutine assemble_hamiltonian_block(symmetry_block_index, mpi_rank, mpi_process_count, column_ends)
#else
    subroutine assemble_hamiltonian_block(symmetry_block_index, mpi_rank, mpi_process_count)
#endif
        use, intrinsic :: iso_fortran_env, only: real64, int64
        use sparse_hamiltonian_storage, only: hamiltonian_values, matrix_partner_indices, stored_segment_end_offsets
        implicit none (type, external)
        integer, intent(in) :: symmetry_block_index, mpi_rank, mpi_process_count
#ifdef CI_MPI
        integer, intent(in) :: column_ends(0:)
#endif
        integer :: i
        if (symmetry_block_index /= 1) error stop "Hamiltonian seam block"
        if (.not. allocated(hamiltonian_values) .or. .not. allocated(matrix_partner_indices)) &
            error stop "assembly needs allocated arrays even on empty ranks"
        if (size(hamiltonian_values) /= count([(mod(i - 1, mpi_process_count) == mpi_rank, i=1,2)]) .or. &
            size(matrix_partner_indices) /= size(hamiltonian_values)) error stop "wrong rank-local storage size"
        if (lbound(stored_segment_end_offsets,1) /= 0 .or. stored_segment_end_offsets(0) /= 0_int64) &
            error stop "missing zero-based offset sentinel"
#ifdef CI_MPI
        if (column_ends(0) /= 0 .or. any(column_ends(1:) /= stored_segment_end_offsets(mpi_rank+1::mpi_process_count))) &
            error stop "invalid compact column ends"
#endif
        hamiltonian_values = 0.0_real64
    end subroutine assemble_hamiltonian_block
end module assemble_hamiltonian_block_interface
