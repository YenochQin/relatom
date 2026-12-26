! Load RMCDHF CSF descriptors on rank 0 and distribute orbital and occupation data.
module mpi_rmcdhf_csf_input
    ! Module dependencies
    use mpi_csf_collectives, only: require_collective_success
    use mpi_shared_csf_descriptors, only: allocate_shared_csf, publish_shared_csf
    use csf_quantum_queries, only: shared_csf_occupations
    use mpi_f08
    use mpi_state, only: mpi_rank
    use rmcdhf_csf_input, only: load_rmcdhf_descriptors
    use orbital_csf_basis, only: csf_count, orbital_count, orbital_principal_n, orbital_kappa, &
        orbital_l, orbital_two_j, orbital_symmetry_labels
    use atomic_calculation_state, only: electron_count
    use hamiltonian_symmetry_blocks, only: symmetry_block_count, csf_counts_by_block
    use level_symmetry_metadata, only: packed_block_symmetries, max_symmetry_blocks
    implicit none (type, external)

    ! Module interface
    private
    public :: load_rmcdhf_descriptors_mpi
contains

    subroutine load_rmcdhf_descriptors_mpi(descriptor_path, expected_core_count, core_subshell_count, &
        block_labels, expected_basis_id)
        ! Arguments
        character(len=*), intent(in) :: descriptor_path
        integer, intent(in) :: expected_core_count
        integer, intent(out) :: core_subshell_count
        character(len=8), intent(in) :: block_labels(:)
        character(len=64), intent(in), optional :: expected_basis_id

        ! Local declarations
        integer :: descriptor_status, mpi_return_code, root_basis_dimensions(5), root_csf_counts_by_block(max_symmetry_blocks)
        character(len=8) :: root_block_labels(max_symmetry_blocks)
        call allocate_shared_csf(csf_count, occupation_only=.true.)
        descriptor_status = 0
        if (mpi_rank == 0) then
            associate(occupations => shared_csf_occupations)
                call load_rmcdhf_descriptors(descriptor_path, expected_core_count, core_subshell_count, block_labels, &
                    descriptor_status, expected_basis_id, occupations)
            end associate
        end if
        call require_collective_success(descriptor_status)
        if (mpi_rank == 0) then
            root_basis_dimensions = [csf_count,orbital_count,electron_count,symmetry_block_count,core_subshell_count]
            root_csf_counts_by_block = 0
            root_csf_counts_by_block(:symmetry_block_count) = csf_counts_by_block(1:symmetry_block_count)
            root_block_labels = ""
            root_block_labels(:symmetry_block_count) = block_labels
        end if
        ! Compare descriptor dimensions and block metadata against the MCP state already installed on each rank.
        call MPI_Bcast(root_basis_dimensions,5,MPI_INTEGER,0,MPI_COMM_WORLD,mpi_return_code)
        if (any(root_basis_dimensions /= [csf_count,orbital_count,electron_count,symmetry_block_count, &
            expected_core_count])) &
            descriptor_status=1
        call require_collective_success(descriptor_status)
        call MPI_Bcast(root_csf_counts_by_block,max_symmetry_blocks,MPI_INTEGER,0,MPI_COMM_WORLD,mpi_return_code)
        call MPI_Bcast(root_block_labels,8*max_symmetry_blocks,MPI_CHARACTER,0,MPI_COMM_WORLD,mpi_return_code)
        if (any(root_csf_counts_by_block(:symmetry_block_count) /= csf_counts_by_block(1:symmetry_block_count))) descriptor_status=1
        if (any(root_block_labels(:symmetry_block_count) /= block_labels)) descriptor_status=1
        call require_collective_success(descriptor_status)
        core_subshell_count=root_basis_dimensions(5)
        call MPI_Bcast(orbital_principal_n,orbital_count,MPI_INTEGER,0,MPI_COMM_WORLD,mpi_return_code)
        call MPI_Bcast(orbital_kappa,orbital_count,MPI_INTEGER,0,MPI_COMM_WORLD,mpi_return_code)
        call MPI_Bcast(orbital_l,orbital_count,MPI_INTEGER,0,MPI_COMM_WORLD,mpi_return_code)
        call MPI_Bcast(orbital_two_j,orbital_count,MPI_INTEGER,0,MPI_COMM_WORLD,mpi_return_code)
        call MPI_Bcast(orbital_symmetry_labels,2*orbital_count,MPI_CHARACTER,0,MPI_COMM_WORLD,mpi_return_code)
        call MPI_Bcast(packed_block_symmetries,max_symmetry_blocks,MPI_INTEGER,0,MPI_COMM_WORLD,mpi_return_code)
        ! The RMCDHF potential path needs the occupation payload only.
        call publish_shared_csf()
    end subroutine load_rmcdhf_descriptors_mpi
end module mpi_rmcdhf_csf_input
