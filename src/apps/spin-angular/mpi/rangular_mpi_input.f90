! Rank zero owns the descriptor stream. Publish each block in the shared pool.
module rangular_mpi_input
    use angular_arguments, only: mpi_angular_input_options => angular_input_options
    use mpi_csf_collectives, only: require_collective_success
    use mpi_shared_csf_descriptors, only: publish_shared_csf
    use mpi_state, only: mpi_rank, mpi_bcast, mpi_integer, mpi_character, mpi_comm_world
    use orbital_csf_basis, only: csf_count, orbital_count, orbital_principal_n, orbital_kappa, &
        orbital_l, orbital_two_j, orbital_symmetry_labels
    use csf_quantum_queries, only: shared_csf_occupations, shared_csf_subshell_codes, shared_csf_angular_codes
    use hamiltonian_symmetry_blocks, only: symmetry_block_count, csf_counts_by_block
    use atomic_calculation_state, only: electron_count
    use csf_descriptor_reader, only: open_descriptor_source, install_descriptor_header, &
        read_descriptor_block, close_descriptor_source
    implicit none (type, external)
    private
    public :: mpi_angular_input_options, load_mpi_angular_header, load_mpi_angular_block, close_mpi_angular_input
contains
    subroutine load_mpi_angular_header(options, permanent_io_directory, core_subshell_count, maximum_symmetry_blocks, block_labels)
        ! Arguments
        type(mpi_angular_input_options), intent(inout) :: options
        character(len=*), intent(in) :: permanent_io_directory
        integer, intent(out) :: core_subshell_count
        integer, intent(in) :: maximum_symmetry_blocks
        character(len=8), intent(out) :: block_labels(:)

        ! Local declarations
        character(len=:), allocatable :: input_path, header_path
        integer :: mpi_status, allocation_status, input_status
        header_path = options%header_filename
        if (mpi_rank == 0 .and. len(header_path) > 0) then
            if (header_path(1:1) /= "/") header_path = trim(permanent_io_directory)//"/"//header_path
        end if
        input_path = options%input_filename
        if (mpi_rank == 0 .and. input_path(1:1) /= "/") input_path = trim(permanent_io_directory)//"/"//input_path
        input_status = 0
        if (mpi_rank == 0) then
            options%input_filename = input_path
            options%header_filename = header_path
            call open_descriptor_source(options%descriptors,input_path,maximum_symmetry_blocks,header_path,status=input_status, &
                spin_angular=.true.)
            if (input_status == 0) call install_descriptor_header(options%descriptors,core_subshell_count,block_labels,input_status)
        end if
        call require_collective_success(input_status)
        allocation_status = 0
        call mpi_bcast(symmetry_block_count,1,mpi_integer,0,mpi_comm_world,mpi_status)
        call mpi_bcast(csf_count,1,mpi_integer,0,mpi_comm_world,mpi_status)
        if (mpi_rank /= 0) then
            allocate(csf_counts_by_block(symmetry_block_count+1),stat=allocation_status)

            block_labels = ""
        end if
        call require_collective_success(allocation_status)
        call mpi_bcast(csf_counts_by_block,symmetry_block_count+1,mpi_integer,0,mpi_comm_world,mpi_status)
        call mpi_bcast(block_labels,8*symmetry_block_count,mpi_character,0,mpi_comm_world,mpi_status)
        call mpi_bcast(core_subshell_count,1,mpi_integer,0,mpi_comm_world,mpi_status)
        call mpi_bcast(electron_count,1,mpi_integer,0,mpi_comm_world,mpi_status)
        call mpi_bcast(orbital_count,1,mpi_integer,0,mpi_comm_world,mpi_status)
        call mpi_bcast(orbital_principal_n,orbital_count,mpi_integer,0,mpi_comm_world,mpi_status)
        call mpi_bcast(orbital_kappa,orbital_count,mpi_integer,0,mpi_comm_world,mpi_status)
        call mpi_bcast(orbital_l,orbital_count,mpi_integer,0,mpi_comm_world,mpi_status)
        call mpi_bcast(orbital_two_j,orbital_count,mpi_integer,0,mpi_comm_world,mpi_status)
        call mpi_bcast(orbital_symmetry_labels,2*orbital_count,mpi_character,0,mpi_comm_world,mpi_status)
    end subroutine load_mpi_angular_header

    subroutine load_mpi_angular_block(options, symmetry_block_index)
        ! Arguments
        type(mpi_angular_input_options), intent(inout) :: options
        integer, intent(in) :: symmetry_block_index

        ! Local declarations
        integer :: input_status
        input_status = 0
        ! Only rank zero decodes the descriptor batches into the shared arrays.
        ! Peers can wait in the status allreduce before the window is published to local readers.
        if (mpi_rank == 0) then
            associate(occupations => shared_csf_occupations, subshell_codes => shared_csf_subshell_codes, &
                angular_codes => shared_csf_angular_codes)
                call read_descriptor_block(options%descriptors,symmetry_block_index, &
                    occupations,subshell_codes,angular_codes,input_status)
            end associate
        end if
        call require_collective_success(input_status)
        call publish_shared_csf()
    end subroutine load_mpi_angular_block

    subroutine close_mpi_angular_input(options)
        ! Arguments
        type(mpi_angular_input_options), intent(inout) :: options
        if (mpi_rank /= 0) return
        call close_descriptor_source(options%descriptors)
    end subroutine close_mpi_angular_input
end module rangular_mpi_input
