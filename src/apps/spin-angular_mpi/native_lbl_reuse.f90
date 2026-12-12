! Adjacent csfs-split layers with unchanged cyclic MPI column ownership.
module native_lbl_reuse
    use iso_fortran_env, only: int64, input_unit, output_unit, iostat_end
    use iso_c_binding, only: c_null_char
    use mpi_state, only: mpi_rank, mpi_bcast, mpi_integer, mpi_comm_world
    use mpi_io_errors, only: fail_input_io_mpi
    use mpi_indexed_mcp, only: indexed_mcp, open_indexed_mcp_reader, mcp_group, read_indexed_directory, &
        validate_indexed_group, contribution_bytes
    use grasp_parameters, only: orbital_index_radix
    use mcp_generation_options, only: angular_coefficient_cutoff
    use csf_descriptor_reader, only: descriptor_source, verify_lbl_reuse
    use state_file_services, only: file_sha256
    implicit none (type, external)
    private
    public :: reuse_source, read_reuse_choice, open_reuse_source, group_cursor, next_group

    type :: reuse_source
        type(indexed_mcp) :: shard
        integer, allocatable :: blocks(:), orbitals(:)
        integer :: block = 0
    end type

    type :: group_cursor
        integer(int64) :: remaining = 0, position, available, previous_label = 0, directory_index
        integer :: slot = 0, buffered = 0, label = 0
        type(mcp_group) :: entries(256)
    end type
contains
    subroutine read_reuse_choice(reuse, save_source)
        use terminal_output, only: write_line
        use input_error_handling, only: flush_answer_prompt
        logical, intent(out) :: reuse, save_source
        character(16) :: answer
        integer :: status, mode

        mode = 0
        if (mpi_rank == 0) then
            call write_line(output_unit, "Reuse spin-angular coefficients from the previous layer?")
            call write_line(output_unit, "  n = full, s = full and save, y = reuse and save")
            call flush_answer_prompt()
            read(input_unit,"(a)",iostat=status) answer
            ! Legacy two-line input ends immediately after the partition choice.
            if (status == iostat_end) answer = "n"
            if (status /= 0 .and. status /= iostat_end) call fail_input_io_mpi(status,input_unit,"LBL reuse choice")
            select case (trim(adjustl(answer)))
            case ("n","N","")
                mode = 0
            case ("s","S")
                mode = 1
            case ("y","Y")
                mode = 2
            case default
                call fail_input_io_mpi(0,input_unit,"expected n, s or y for LBL reuse")
            end select
        end if
        call mpi_bcast(mode,1,mpi_integer,0,mpi_comm_world,status)
        reuse = mode == 2
        save_source = mode /= 0
    end subroutine

    subroutine verify_receipt(shard)
        type(indexed_mcp), intent(in) :: shard
        character(128) :: magic, basis, digest, completion
        character(64) :: actual
        integer :: unit, status, radix
        real(kind(angular_coefficient_cutoff)) :: cutoff

        open(newunit=unit,file=shard%output_path//".lbl-source",status="old",action="read",iostat=status)
        if (status /= 0) call fail_input_io_mpi(status,shard%unit,"missing LBL source receipt")
        read(unit,"(a)",iostat=status) magic
        if (status == 0) read(unit,"(a)",iostat=status) basis
        if (status == 0) read(unit,*,iostat=status) radix, cutoff
        if (status == 0) read(unit,"(a)",iostat=status) digest
        if (status == 0) read(unit,"(a)",iostat=status) completion
        close(unit)
        if (status /= 0) call fail_input_io_mpi(status,shard%unit,"incomplete LBL source receipt")
        if (magic /= "GRASP-LBL-SOURCE-1" .or. basis /= shard%basis_id .or. completion /= "complete" .or. &
            radix /= orbital_index_radix .or. transfer(cutoff,0_int64) /= transfer(angular_coefficient_cutoff,0_int64)) &
            call fail_input_io_mpi(0,shard%unit,"incompatible LBL source receipt")
        status = file_sha256(shard%output_path//c_null_char,actual)
        if (status /= 0) call fail_input_io_mpi(status,shard%unit,"cannot hash LBL shard")
        if (actual /= digest) call fail_input_io_mpi(0,shard%unit,"LBL shard checksum mismatch")
    end subroutine

    subroutine open_reuse_source(reuse, prefix, descriptors, core_count, block_labels)
        use orbital_csf_basis, only: orbital_two_j, orbital_count
        use atomic_calculation_state, only: electron_count
        use hamiltonian_symmetry_blocks, only: csf_counts_by_block, symmetry_block_count
        type(reuse_source), intent(out) :: reuse
        character(*), intent(in) :: prefix
        type(descriptor_source), intent(inout) :: descriptors
        integer, intent(in) :: core_count
        character(*), intent(in) :: block_labels(:)
        integer :: status, block, parent

        associate(old => reuse%shard)
            call open_indexed_mcp_reader(old,prefix,symmetry_block_count)
            if (old%interaction_flags /= 0 .or. old%max_rank > maxval(orbital_two_j(:orbital_count)) .or. &
                old%core_count /= core_count .or. old%electron_count /= electron_count .or. &
                old%orbital_count > orbital_count) call fail_input_io_mpi(0,old%unit,"incompatible LBL source")
            call verify_receipt(old)
            allocate(reuse%blocks(symmetry_block_count),reuse%orbitals(old%orbital_count))
            if (mpi_rank == 0) then
                call verify_lbl_reuse(descriptors,old%basis_id,old%block_sizes,reuse%blocks,reuse%orbitals,status)
                if (status /= 0) call fail_input_io_mpi(status,old%unit,"invalid LBL headers or descriptors")
            end if
            call mpi_bcast(reuse%blocks,symmetry_block_count,mpi_integer,0,mpi_comm_world,status)
            call mpi_bcast(reuse%orbitals,old%orbital_count,mpi_integer,0,mpi_comm_world,status)
            do block = 1, symmetry_block_count
                parent = reuse%blocks(block)
                if (parent == 0) cycle
                if (old%block_labels(parent) /= block_labels(block) .or. &
                    old%block_sizes(parent) > csf_counts_by_block(block)) &
                    call fail_input_io_mpi(0,old%unit,"incompatible LBL block")
            end do
        end associate
    end subroutine

    ! Advance through the existing sorted directory in bounded batches. An ordered
    ! embedding preserves the order of both two- and four-digit integral labels.
    subroutine next_group(cursor, reuse, channel, first)
        type(group_cursor), intent(inout) :: cursor
        type(reuse_source), intent(in) :: reuse
        integer, intent(in) :: channel
        logical, intent(in) :: first
        integer :: block, digit, index
        integer(int64) :: label, factor, mapped
        if (first) then
            cursor%label = 0
            cursor%slot = 0
            cursor%buffered = 0
            cursor%previous_label = 0
        end if
        block = reuse%block
        if (block == 0) return
        associate(old => reuse%shard)
            if (channel > old%max_rank+2) return
            if (first) then
                cursor%remaining = old%group_counts(channel,block)
                cursor%directory_index = old%first_groups(channel,block)
                cursor%available = old%channel_counts(channel,block)
                cursor%position = old%sparse_positions(block) + 4*(old%column_counts(block)+old%row_counts(block)) &
                    + contribution_bytes*sum(old%channel_counts(:channel-1,block))
            end if
            if (cursor%remaining == 0) then
                if (cursor%available /= 0) call fail_input_io_mpi(0,old%unit,"incomplete LBL channel")
                cursor%label = 0
                return
            end if
            if (cursor%slot == cursor%buffered) then
                cursor%buffered = int(min(cursor%remaining,size(cursor%entries,kind=int64)))
                call read_indexed_directory(old,cursor%directory_index,cursor%entries(:cursor%buffered))
                cursor%directory_index = cursor%directory_index + cursor%buffered
                cursor%slot = 0
            end if
            cursor%slot = cursor%slot + 1
            associate(entry => cursor%entries(cursor%slot))
                call validate_indexed_group(old,cursor%position,cursor%available,cursor%previous_label,entry,channel == 1)
                cursor%remaining = cursor%remaining - 1
                cursor%available = cursor%available - entry%count
                cursor%position = cursor%position + entry%bytes
                cursor%previous_label = entry%label
                label = entry%label
            end associate
            mapped = 0
            factor = 1
            do digit = 1, merge(2,4,channel == 1)
                index = int(mod(label,int(orbital_index_radix,int64)))
                mapped = mapped + factor*reuse%orbitals(index)
                label = label / orbital_index_radix
                factor = factor * orbital_index_radix
            end do
            if (mapped > huge(0)) call fail_input_io_mpi(0,old%unit,"LBL integral label overflow")
            cursor%label = int(mapped)
        end associate
    end subroutine
end module native_lbl_reuse
