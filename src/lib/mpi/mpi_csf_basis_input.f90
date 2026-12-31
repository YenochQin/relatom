! Load a complete CSF basis on rank 0 and distribute it to the consumers.
module mpi_csf_basis_input
    ! Module dependencies
    use iso_fortran_env, only: int8
    use mpi_csf_collectives, only: require_collective_success
    use mpi_shared_csf_descriptors, only: allocate_shared_csf, publish_shared_csf, shared_csf_pool
    use csf_quantum_queries, only: shared_csf_occupations, shared_csf_subshell_codes, shared_csf_angular_codes
    use mpi_f08
    use mpi_state, only: mpi_rank
    use csf_full_basis_reader, only: open_full_csf_basis, read_full_basis
    use csf_descriptor_reader, only: descriptor_source, loaded_csf_basis_id, close_descriptor_source
    use orbital_csf_basis, only: csf_count, orbital_count, orbital_principal_n, orbital_kappa, &
        orbital_l, orbital_two_j, orbital_symmetry_labels
    use atomic_calculation_state, only: electron_count
    use csf_basis_blocks, only: basis_block_count, cumulative_csf_counts
    implicit none (type, external)

    ! Module interface
    private
    public :: load_csf_basis_mpi
contains

    subroutine load_csf_basis_mpi(descriptor_path,core_subshell_count,pool)
        ! Arguments
        character(len=*), intent(in) :: descriptor_path
        integer, optional, intent(out) :: core_subshell_count
        type(shared_csf_pool), asynchronous, optional, intent(inout) :: pool

        ! Local declarations
        type(descriptor_source) :: basis_reader
        integer :: core_count, descriptor_status, mpi_return_code, root_basis_dimensions(5), total_csf_count
        integer(int8), pointer, contiguous :: occupations(:,:), subshell_codes(:,:,:), angular_codes(:,:)

        descriptor_status = 0
        if (mpi_rank == 0) call open_full_csf_basis(basis_reader,descriptor_path,descriptor_status,spin_angular=.true.)
        call require_collective_success(descriptor_status)
        total_csf_count = basis_reader%total_csf_count
        call MPI_Bcast(total_csf_count,1,MPI_INTEGER,0,MPI_COMM_WORLD,mpi_return_code)
        call require_collective_success(mpi_return_code)
        if (present(pool)) then
            call pool%allocate(total_csf_count)
            occupations => pool%occupations
            subshell_codes => pool%subshell_codes
            angular_codes => pool%angular_codes
        else
            call allocate_shared_csf(total_csf_count)
            occupations => shared_csf_occupations
            subshell_codes => shared_csf_subshell_codes
            angular_codes => shared_csf_angular_codes
        end if
        if (mpi_rank == 0) then
            call read_full_basis(basis_reader,core_count,occupations,subshell_codes,angular_codes,descriptor_status)
            call close_descriptor_source(basis_reader)
        end if
        call require_collective_success(descriptor_status)
        ! Broadcast the descriptor digest and dimensions with the original CSF order preserved.
        if (mpi_rank == 0) root_basis_dimensions=[csf_count,orbital_count,electron_count,basis_block_count,core_count]
        call MPI_Bcast(root_basis_dimensions,5,MPI_INTEGER,0,MPI_COMM_WORLD,mpi_return_code)
        call MPI_Bcast(loaded_csf_basis_id,len(loaded_csf_basis_id),MPI_CHARACTER,0,MPI_COMM_WORLD,mpi_return_code)
        csf_count=root_basis_dimensions(1)
        orbital_count=root_basis_dimensions(2)
        electron_count=root_basis_dimensions(3)
        basis_block_count=root_basis_dimensions(4)
        if (present(core_subshell_count)) core_subshell_count=root_basis_dimensions(5)
        call MPI_Bcast(cumulative_csf_counts,size(cumulative_csf_counts),MPI_INTEGER,0,MPI_COMM_WORLD,mpi_return_code)
        call MPI_Bcast(orbital_principal_n,orbital_count,MPI_INTEGER,0,MPI_COMM_WORLD,mpi_return_code)
        call MPI_Bcast(orbital_kappa,orbital_count,MPI_INTEGER,0,MPI_COMM_WORLD,mpi_return_code)
        call MPI_Bcast(orbital_l,orbital_count,MPI_INTEGER,0,MPI_COMM_WORLD,mpi_return_code)
        call MPI_Bcast(orbital_two_j,orbital_count,MPI_INTEGER,0,MPI_COMM_WORLD,mpi_return_code)
        call MPI_Bcast(orbital_symmetry_labels,2*orbital_count,MPI_CHARACTER,0,MPI_COMM_WORLD,mpi_return_code)
        if (present(pool)) then
            pool%basis_ids(1) = loaded_csf_basis_id
            pool%block_ends = cumulative_csf_counts(:basis_block_count)
            call pool%publish()
        else
            call publish_shared_csf()
        end if
    end subroutine load_csf_basis_mpi
end module mpi_csf_basis_input
