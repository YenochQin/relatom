! Open this rank's ANG-CSFS staging shard with the shared basis and interaction metadata.
module open_mcp_outputs_mpi_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: open_mcp_outputs_mpi
contains

    subroutine open_mcp_outputs_mpi(core_subshell_count, path, descriptors, output)
        ! Module dependencies
        use angular_output, only: angular_writer, generation_busy
        use iso_fortran_env, only: int64
        use mpi_f08, only: mpi_integer8, mpi_allreduce, mpi_lor, mpi_success
        use mpi_io_errors, only: fail_input_io_mpi
        use mpi_state, only: mpi_process_count
        use level_symmetry_metadata, only: packed_block_symmetries
        use hamiltonian_symmetry_blocks, only: symmetry_block_count, csf_counts_by_block
        use csf_descriptor_reader, only: descriptor_source
        use mpi_csf_collectives, only: require_collective_success
        use csf_block_cutoffs, only: active_csf_cutoffs
        use mcp_generation_options, only: diagonal_only, max_coulomb_multipole_rank, use_first_order_restriction
        use orbital_csf_basis, only: orbital_two_j, orbital_count
        use atomic_calculation_state, only: electron_count
        use mpi_state, only: mpi_bcast, mpi_comm_world, mpi_error_code, mpi_character, mpi_integer, mpi_logical, mpi_rank

        ! Procedure interfaces
        use read_calculation_options_interface, only: read_calculation_options
        implicit none (type, external)

        ! Arguments
        integer , intent(in) :: core_subshell_count
        character(*), intent(in) :: path
        integer(int64) :: generation
        type(descriptor_source), intent(in) :: descriptors
        type(angular_writer), intent(out) :: output

        !  Local declarations
        logical :: busy,any_busy
        integer :: interaction_input_status,order
        character(len=64) :: basis_id

        interaction_input_status = 0
        if (mpi_rank == 0) call read_calculation_options(descriptors, interaction_input_status)
        call require_collective_success(interaction_input_status)

        call mpi_bcast (active_csf_cutoffs, size(active_csf_cutoffs), mpi_integer, 0, mpi_comm_world, mpi_error_code)
        call mpi_bcast (diagonal_only,  1,mpi_logical,0,mpi_comm_world,mpi_error_code)
        call mpi_bcast (use_first_order_restriction,1,mpi_logical,0,mpi_comm_world,mpi_error_code)

        max_coulomb_multipole_rank = maxval(orbital_two_j(:orbital_count))
        if (mpi_rank == 0) then
            basis_id = descriptors%basis_id
            call system_clock(generation)
        end if
        call mpi_bcast(generation,1,mpi_integer8,0,mpi_comm_world,mpi_error_code)
        if (mpi_error_code /= mpi_success) call fail_input_io_mpi(mpi_error_code,-1,"Broadcast angular generation")
        if (generation < 0) call fail_input_io_mpi(0,-1,"Angular generation clock unavailable")
        do
            busy = generation_busy(path,generation)
            call mpi_allreduce(busy,any_busy,1,mpi_logical,mpi_lor,mpi_comm_world,mpi_error_code)
            if (mpi_error_code /= mpi_success) call fail_input_io_mpi(mpi_error_code,-1,"Check angular generation")
            if (.not. any_busy) exit
            if (generation == huge(generation)) call fail_input_io_mpi(0,-1,"Angular generation overflow")
            generation = generation+1
        end do
        call mpi_bcast(packed_block_symmetries,symmetry_block_count,mpi_integer,0,mpi_comm_world,mpi_error_code)
        call mpi_bcast(basis_id,len(basis_id),mpi_character,0,mpi_comm_world,mpi_error_code)
        call output%open(path,mpi_rank,mpi_process_count,generation,core_subshell_count,max_coulomb_multipole_rank, &
            electron_count,orbital_count,csf_counts_by_block(1:symmetry_block_count), &
            merge(1,0,diagonal_only)+merge(2,0,use_first_order_restriction),basis_id)
        order=output%header%order_kind
        call mpi_bcast(order,1,mpi_integer,0,mpi_comm_world,mpi_error_code)
        if (mpi_error_code/=mpi_success .or. order/=output%header%order_kind) &
            call fail_input_io_mpi(mpi_error_code,-1,"Inconsistent RELATOM_ANGULAR_WINDOW_POWER")
    end subroutine open_mcp_outputs_mpi
end module open_mcp_outputs_mpi_interface
