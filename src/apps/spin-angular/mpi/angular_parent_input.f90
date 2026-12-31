! Adjacent V3 layers may reuse only the verified prefix owned by this rank.
module angular_parent_input
    use application_config, only: config_error
    use iso_fortran_env, only: output_unit
    use mpi_state, only: mpi_rank, mpi_comm_world
    use mpi_f08, only: mpi_bcast, mpi_integer, mpi_success
    use mpi_io_errors, only: fail_input_io_mpi
    use mpi_angular_shards, only: open_angular_shards
    use angular_output, only: angular_parent
    use angular_window_writer, only: selected_order
    use angular_staging_config, only: segment_capacity
    use csf_descriptor_reader, only: descriptor_source, verify_lbl_reuse, descriptor_block_label
    implicit none (type, external)
    private
    public :: open_parent, check_parent_shards
contains
    ! A completely absent previous layer is a cold start. A partial set
    ! must never be combined with shards from a fresh generation.
    subroutine check_parent_shards(path,reuse)
        use mpi_f08, only: mpi_allreduce, mpi_sum
        use mpi_state, only: mpi_process_count
        character(*), intent(in) :: path
        logical, intent(inout) :: reuse
        integer :: status, available
        logical :: exists

        if (.not.reuse) return
        inquire(file=path,exist=exists,iostat=status)
        if (status/=0) call config_error("reuse","cannot inspect "//path)
        call mpi_allreduce(merge(1,0,exists),available,1,mpi_integer,mpi_sum,mpi_comm_world,status)
        if (status/=mpi_success) call fail_input_io_mpi(status,-1,"check parent angular shards")
        if (available==0) then
            reuse = .false.
            if (mpi_rank==0) write(output_unit,'(a)') "No parent angular shards found. Generating all coefficients."
        else if (available/=mpi_process_count) then
            call config_error("reuse","incomplete set of parent angular shards")
        end if
    end subroutine

    subroutine open_parent(parent,path,descriptors,core,labels)
        use orbital_csf_basis, only: orbital_two_j, orbital_count
        use atomic_calculation_state, only: electron_count
        use hamiltonian_symmetry_blocks, only: csf_counts_by_block, symmetry_block_count
        type(angular_parent), intent(inout) :: parent
        character(*), intent(in) :: path
        type(descriptor_source), intent(inout) :: descriptors
        integer, intent(in) :: core
        character(8), intent(in) :: labels(:)
        integer :: status, block, source, unit

        call open_angular_shards(parent%dataset,path,symmetry_block_count)
        unit = parent%dataset%file%unit
        associate(h=>parent%dataset%file%header,b=>parent%dataset%file%blocks)
            if (h%order_kind/=selected_order() .or. h%segment_capacity/=segment_capacity) &
                call fail_input_io_mpi(0,unit,"Incompatible LBL layout: match window power and segment capacity")
            if (h%interaction_flags /= 0 .or. h%max_multipole_rank > maxval(orbital_two_j(:orbital_count)) .or. &
                h%core_subshell_count /= core .or. h%electron_count /= electron_count .or. &
                h%orbital_count > orbital_count) call fail_input_io_mpi(0,unit,"Incompatible LBL source")
            allocate(parent%blocks(symmetry_block_count),parent%orbitals(h%orbital_count))
            if (mpi_rank == 0) then
                call verify_lbl_reuse(descriptors,parent%dataset%basis_id,b%csf_count,parent%blocks,parent%orbitals,status)
                if (status /= 0) call fail_input_io_mpi(status,unit,"Invalid LBL headers or descriptors")
            end if
            call mpi_bcast(parent%blocks,size(parent%blocks),mpi_integer,0,mpi_comm_world,status)
            if (status /= mpi_success) call fail_input_io_mpi(status,unit,"Broadcast LBL blocks")
            call mpi_bcast(parent%orbitals,size(parent%orbitals),mpi_integer,0,mpi_comm_world,status)
            if (status /= mpi_success) call fail_input_io_mpi(status,unit,"Broadcast LBL orbitals")
            if (any(parent%orbitals < 1) .or. any(parent%orbitals > orbital_count) .or. &
                any(parent%orbitals(2:) <= parent%orbitals(:size(parent%orbitals)-1))) &
                call fail_input_io_mpi(0,unit,"LBL orbital map must be strictly increasing")
            do block = 1, symmetry_block_count
                source = parent%blocks(block)
                if (source == 0) cycle
                if (source < 1 .or. source > size(b)) call fail_input_io_mpi(0,unit,"Invalid LBL block index")
                if (descriptor_block_label(b(source)%two_j,b(source)%parity) /= labels(block) .or. &
                    b(source)%csf_count > csf_counts_by_block(block)) call fail_input_io_mpi(0,unit,"Incompatible LBL block")
            end do
        end associate
    end subroutine
end module angular_parent_input
