! Rank-local GMCPIDX1 stream format with one-based, 64-bit byte positions.
module mpi_indexed_mcp
    use iso_c_binding, only: c_char, c_int, c_null_char
    use iso_fortran_env, only: int32, int64, real64, file_storage_size
    use ieee_arithmetic, only: ieee_support_datatype
    use grasp_parameters, only: orbital_index_radix
    use angular_reader, only: decode_mcp_label
    use mpi_state, only: mpi_rank, mpi_process_count, mpi_bcast, mpi_comm_world, mpi_integer8, mpi_error_code, &
        mpi_barrier, mpi_character
    use mpi_work_paths, only: mpi_scratch_directory
    use calculation_state_files, only: mpi_rank_label
    use mpi_io_errors, only: fail_input_io_mpi
    implicit none (type, external)
    private

    public :: indexed_mcp, open_indexed_mcp_writer, finish_indexed_mcp, open_indexed_mcp_reader, close_indexed_mcp
    public :: finish_indexed_columns, write_indexed_sparse, write_indexed_group, start_indexed_channel, read_indexed_sparse
    public :: read_indexed_contributions, indexed_column_count, decode_mcp_label
    public :: mcp_segment_size, mcp_group, contribution_bytes, mcp_group_directory_bytes
    public :: read_indexed_directory, validate_indexed_group, check_sparse_structure
    public :: mpi_spin_angular_prefix, mpi_spin_angular_input_prefix

    character(len=8), parameter :: magic = "GMCPIDX1", complete_magic = "MCPDONE1"
    character(*), parameter :: index_suffix = ".spin-angular-index"
    integer(int32), parameter :: layout(8) = [1_int32, int(z'01020304',int32), 4_int32, 8_int32, 8_int32, &
        int(orbital_index_radix,int32), 1_int32, 1_int32]
    integer(int64), parameter :: header_bytes = 8 + 4*size(layout) + 8*12 + 64
    integer(int64), parameter :: block_entry_bytes = 8 + 8*5, channel_entry_bytes = 8*3
    integer(int64), parameter :: footer_bytes = 8 + 8*3, mcp_group_directory_bytes = 8*4
    integer(int64), parameter :: contribution_bytes = 16
    integer, parameter :: mcp_segment_size = 65536

    ! A group directory entry records the payload position, byte length, packed label and entry count.
    type :: mcp_group
        integer(int64) :: position, bytes, label, count
    end type
    type :: indexed_mcp
        integer :: unit = -1, scratch = -1
        integer :: core_count, block_count, max_rank, electron_count, csf_count, orbital_count
        integer :: interaction_flags
        character(len=64) :: basis_id
        character(:), allocatable :: output_path, staging_path
        character(len=8), allocatable :: block_labels(:)
        integer(int64), allocatable :: block_sizes(:), cutoffs(:), sparse_positions(:), row_counts(:), column_counts(:)
        ! Channel 1 is T; channels 2 and above are V(0), V(1), ...
        integer(int64), allocatable :: group_counts(:,:), first_groups(:,:), channel_counts(:,:)
        integer(int64) :: group_count = 0, directory, generation, next_position
        integer :: block = 0, channel = 0
    end type

    interface
        function rename_shard(source, destination) bind(C, name="rename") result(status)
            import c_char, c_int
            implicit none (type, external)
            character(kind=c_char), intent(in) :: source(*), destination(*)
            integer(c_int) :: status
        end function rename_shard
    end interface

contains

    function mpi_spin_angular_prefix(startup_directory, scratch_root) result(prefix)
        character(*), intent(in) :: startup_directory, scratch_root
        character(:), allocatable :: prefix
        prefix = mpi_scratch_directory(startup_directory, scratch_root, mpi_rank)//"/mpi_"//mpi_rank_label(mpi_rank)
    end function mpi_spin_angular_prefix

    ! Select one layout collectively. A partial new generation must never borrow older flat shards.
    function mpi_spin_angular_input_prefix(startup_directory, scratch_root) result(prefix)
        use mpi_f08, only: mpi_allreduce, mpi_logical, mpi_lor, mpi_success
        character(*), intent(in) :: startup_directory, scratch_root
        character(:), allocatable :: prefix, flat_prefix
        logical :: local_shards(2), available_layouts(2)
        integer :: status

        prefix = mpi_spin_angular_prefix(startup_directory, scratch_root)
        flat_prefix = mpi_scratch_directory(startup_directory, scratch_root)//"/mpi_"//mpi_rank_label(mpi_rank)
        inquire(file=prefix//index_suffix, exist=local_shards(1))
        inquire(file=flat_prefix//index_suffix, exist=local_shards(2))
        call mpi_allreduce(local_shards, available_layouts, 2, mpi_logical, mpi_lor, mpi_comm_world, status)
        if (status /= mpi_success) call fail_input_io_mpi(status, -1, "select spin-angular shard directory")
        if (.not. available_layouts(1) .and. available_layouts(2)) prefix = flat_prefix
    end function mpi_spin_angular_input_prefix

    subroutine check_format(unit)
        integer, intent(in) :: unit
        if (file_storage_size /= 8 .or. storage_size(0) /= 32 .or. .not. ieee_support_datatype(0.0_real64)) &
            call fail_input_io_mpi(0, unit, "spin-angular index unsupported integer, real, or file storage representation")
    end subroutine check_format

    subroutine verify(condition, file, context, status)
        logical, intent(in) :: condition
        type(indexed_mcp), intent(in) :: file
        character(*), intent(in) :: context
        integer, intent(in), optional :: status
        if (condition) return
        if (present(status)) call fail_input_io_mpi(status, file%unit, "spin-angular index "//context)
        call fail_input_io_mpi(0, file%unit, "spin-angular index "//context)
    end subroutine verify

    pure integer(int64) function table_end(file) result(position)
        type(indexed_mcp), intent(in) :: file
        position = header_bytes + file%block_count*(block_entry_bytes + (file%max_rank+2)*channel_entry_bytes) + 1
    end function table_end

    subroutine allocate_block_tables(file)
        type(indexed_mcp), intent(inout) :: file
        integer :: block_count, channel_count, allocation_status
        block_count = file%block_count
        channel_count = file%max_rank + 2
        allocate(file%block_labels(block_count), file%block_sizes(block_count), file%cutoffs(block_count), &
            file%sparse_positions(block_count), &
            file%row_counts(block_count), file%column_counts(block_count), file%group_counts(channel_count,block_count), &
            file%first_groups(channel_count,block_count), file%channel_counts(channel_count,block_count), stat=allocation_status)
        call verify(allocation_status == 0, file, "allocate block directory", allocation_status)
    end subroutine allocate_block_tables

    subroutine write_header(file)
        type(indexed_mcp), intent(in) :: file
        integer :: write_status, block_index
        write(file%unit, pos=1, iostat=write_status) magic, layout, int(mpi_rank,int64), int(mpi_process_count,int64), &
            int(file%core_count,int64), int(file%block_count,int64), int(file%max_rank,int64), int(file%electron_count,int64), &
            int(file%csf_count,int64), int(file%orbital_count,int64), int(file%interaction_flags,int64), &
            file%generation, file%directory, file%group_count, file%basis_id
        call verify(write_status == 0, file, "write header", write_status)
        do block_index = 1, file%block_count
            write(file%unit, iostat=write_status) file%block_labels(block_index), file%block_sizes(block_index), &
                file%cutoffs(block_index), &
                file%sparse_positions(block_index), file%column_counts(block_index), file%row_counts(block_index), &
                file%first_groups(:,block_index), file%group_counts(:,block_index), file%channel_counts(:,block_index)
            call verify(write_status == 0, file, "write block directory", write_status)
        end do
    end subroutine write_header

    subroutine open_indexed_mcp_writer(file, prefix, core, max_rank, electrons, orbitals, sizes, labels, cutoffs, flags, basis_id)
        type(indexed_mcp), intent(out) :: file
        character(*), intent(in) :: prefix, labels(:)
        character(len=64), intent(in) :: basis_id
        integer, intent(in) :: core, max_rank, electrons, orbitals, sizes(:), cutoffs(:), flags
        integer :: open_status
        integer(int64) :: total_csf_count
        character(len=32) :: generation_text
        call check_format(-1)
        total_csf_count = sum(int(sizes,int64))
        call verify(size(sizes) > 0 .and. size(labels) == size(sizes) .and. size(cutoffs) == size(sizes) .and. &
            all(sizes > 0) .and. total_csf_count < huge(0), file, "invalid writer basis dimensions")
        ! Use one generation for all ranks. Each writer opens a private staging path in the target directory.
        if (mpi_rank == 0) call system_clock(file%generation)
        call mpi_bcast(file%generation, 1, mpi_integer8, 0, mpi_comm_world, mpi_error_code)
        write(generation_text,"(I0)") file%generation
        file%output_path = trim(prefix)//index_suffix
        file%staging_path = file%output_path//".part-"//trim(generation_text)
        open(newunit=file%unit, file=file%staging_path, form="unformatted", access="stream", &
            status="new", action="readwrite", iostat=open_status)
        call verify(open_status == 0, file, "create "//file%staging_path, open_status)
        open(newunit=file%scratch, form="unformatted", access="stream", status="scratch", iostat=open_status, &
            action="readwrite")
        call verify(open_status == 0, file, "open temporary group directory", open_status)
        file%core_count = core
        file%max_rank = max_rank
        file%electron_count = electrons
        file%orbital_count = orbitals
        file%block_count = size(sizes)
        file%csf_count = int(total_csf_count)
        file%interaction_flags = flags
        file%basis_id = basis_id
        call allocate_block_tables(file)
        file%block_labels = labels
        file%block_sizes = sizes
        file%cutoffs = cutoffs
        file%sparse_positions = 0
        file%column_counts = 0
        file%row_counts = 0
        file%first_groups = 0
        file%group_counts = 0
        file%channel_counts = 0
        file%directory = 0
        call write_header(file)
        file%next_position = table_end(file)
    end subroutine open_indexed_mcp_writer

    ! Count columns starting at rank+1 and stepping by the process count. Some ranks can own zero columns.
    pure integer function indexed_column_count(csf_count, rank, ranks) result(columns)
        integer, intent(in) :: csf_count, rank, ranks
        columns = 0
        if (csf_count > rank) columns = 1 + (csf_count-1-rank)/ranks
    end function indexed_column_count

    subroutine register_sparse_block(file, block, ends, row_count)
        type(indexed_mcp), intent(inout) :: file
        integer, intent(in) :: block, ends(:), row_count
        call verify(block == file%block+1 .and. block <= file%block_count, file, "out-of-order sparse block")
        if (file%block > 0) call verify(file%channel == file%max_rank+2, file, "incomplete previous block")
        call verify(size(ends) == indexed_column_count(int(file%block_sizes(block)),mpi_rank,mpi_process_count), &
            file, "invalid compact column count")
        call verify(row_count >= 0 .and. row_count < huge(0), file, "invalid sparse row count")
        file%block = block
        file%channel = 0
        file%sparse_positions(block) = file%next_position
        file%column_counts(block) = size(ends,kind=int64)
        file%row_counts(block) = int(row_count,int64)
        file%next_position = file%next_position + 4*(file%column_counts(block)+file%row_counts(block))
    end subroutine register_sparse_block

    ! The column builder has already written validated row segments after this table.
    subroutine finish_indexed_columns(file, block, ends, row_count)
        type(indexed_mcp), intent(inout) :: file
        integer, intent(in) :: block, ends(:), row_count
        integer :: status
        call register_sparse_block(file, block, ends, row_count)
        if (size(ends) == 0) return
        write(file%unit,pos=file%sparse_positions(block),iostat=status) ends
        call verify(status == 0,file,"write compact column ends",status)
    end subroutine finish_indexed_columns

    subroutine write_indexed_sparse(file, block, ends, rows)
        type(indexed_mcp), intent(inout) :: file
        integer, intent(in) :: block, ends(:), rows(:)
        integer :: write_status
        call verify(size(rows,kind=int64) < huge(0), file, "sparse positions exceed 32-bit capacity")
        call check_sparse_structure(ends,rows,file%unit,"spin-angular index write")
        call register_sparse_block(file, block, ends, size(rows))
        write(file%unit, pos=file%sparse_positions(block), iostat=write_status) ends, rows
        call verify(write_status == 0, file, "write sparse structure", write_status)
    end subroutine write_indexed_sparse

    subroutine start_indexed_channel(file, channel)
        type(indexed_mcp), intent(inout) :: file
        integer, intent(in) :: channel
        call verify(file%block > 0 .and. channel == file%channel+1 .and. channel <= file%max_rank+2, &
            file, "out-of-order channel")
        file%channel = channel
        file%first_groups(channel,file%block) = file%group_count + 1
    end subroutine start_indexed_channel

    subroutine write_indexed_group(file, label, columns, positions, coefficients, source, retained)
        type(indexed_mcp), intent(inout) :: file
        integer, intent(in) :: label, columns(:), positions(:)
        real(real64), intent(in) :: coefficients(:)
        type(indexed_mcp), optional, intent(in) :: source
        type(mcp_group), optional, intent(in) :: retained
        integer :: write_status, channel_index, block_index, contribution_index
        integer(int64) :: new_count
        integer(int64) :: contribution_count, payload_byte_count, first_segment_entry, last_segment_entry
        call verify(file%block > 0 .and. file%channel > 0, file, "group written before channel")
        new_count = size(coefficients,kind=int64)
        contribution_count = new_count
        if (present(retained)) then
            call verify(present(source),file,"missing source for retained group")
            contribution_count = contribution_count + retained%count
        end if
        call verify(contribution_count > 0 .and. contribution_count < huge(0) .and. &
            size(columns,kind=int64) == new_count .and. &
            size(positions,kind=int64) == new_count, file, "invalid group size for in-memory sorter")
        payload_byte_count = contribution_bytes*contribution_count
        call verify(payload_byte_count <= huge(payload_byte_count)-file%next_position, file, "contribution byte offset overflow")
        ! Stage the directory entry separately. The payload stores CSF columns, local sparse positions and coefficients.
        write(file%scratch, iostat=write_status) file%next_position, payload_byte_count, int(label,int64), contribution_count
        call verify(write_status == 0, file, "write group directory", write_status)
        if (present(retained)) call copy_group_payload(source, retained, file)
        do first_segment_entry = 1, new_count, mcp_segment_size
            last_segment_entry = min(new_count,first_segment_entry+mcp_segment_size-1)
            write(file%unit, pos=file%next_position, iostat=write_status) (columns(contribution_index), &
                positions(contribution_index),coefficients(contribution_index),contribution_index=int(first_segment_entry), &
                int(last_segment_entry))
            call verify(write_status == 0, file, "write contribution segment", write_status)
            file%next_position = file%next_position + contribution_bytes*(last_segment_entry-first_segment_entry+1)
        end do
        block_index = file%block
        channel_index = file%channel
        file%group_count = file%group_count + 1
        file%group_counts(channel_index,block_index) = file%group_counts(channel_index,block_index) + 1
        file%channel_counts(channel_index,block_index) = file%channel_counts(channel_index,block_index) + contribution_count
    end subroutine write_indexed_group

    ! Identical rank layout and prefix order preserve every old column and sparse position.
    subroutine copy_group_payload(source, group, target)
        type(indexed_mcp), intent(in) :: source
        type(mcp_group), intent(in) :: group
        type(indexed_mcp), intent(inout) :: target
        integer(int64) :: offset, length
        integer :: status
        character(65536) :: buffer
        do offset = 0, group%bytes-1, len(buffer)
            length = min(group%bytes-offset, len(buffer,kind=int64))
            read(source%unit,pos=group%position+offset,iostat=status) buffer(:length)
            call verify(status == 0,source,"read retained contributions",status)
            write(target%unit,pos=target%next_position,iostat=status) buffer(:length)
            call verify(status == 0,target,"write retained contributions",status)
            target%next_position = target%next_position + length
        end do
    end subroutine

    ! Append the directory and rewrite the header, then synchronize before writing completion footers.
    ! After every staged file closes, publish each shard by renaming it and synchronize again.
    subroutine finish_indexed_mcp(file)
        type(indexed_mcp), intent(inout) :: file
        integer(int64) :: first_directory_entry
        integer :: io_status, segment_entry_count
        integer :: publish_status
        integer(int64), allocatable :: directory_buffer(:,:)
        call verify(file%block == file%block_count .and. file%channel == file%max_rank+2, file, "incomplete output")
        allocate(directory_buffer(4,mcp_segment_size))
        file%directory = file%next_position
        call verify(file%group_count <= (huge(first_directory_entry)-file%directory-footer_bytes)/mcp_group_directory_bytes, &
            file, "directory byte offset overflow")
        do first_directory_entry = 1, file%group_count, mcp_segment_size
            segment_entry_count = int(min(int(mcp_segment_size,int64),file%group_count-first_directory_entry+1))
            read(file%scratch, pos=1+mcp_group_directory_bytes*(first_directory_entry-1), iostat=io_status) directory_buffer &
                (:,:segment_entry_count)
            call verify(io_status == 0, file, "read temporary directory", io_status)
            write(file%unit, pos=file%next_position, iostat=io_status) directory_buffer(:,:segment_entry_count)
            call verify(io_status == 0, file, "append group directory", io_status)
            file%next_position = file%next_position + mcp_group_directory_bytes*segment_entry_count
        end do
        close(file%scratch, iostat=io_status)
        call verify(io_status == 0, file, "close temporary directory", io_status)
        call write_header(file)
        flush(file%unit, iostat=io_status)
        call verify(io_status == 0, file, "flush shard before completion", io_status)
        call mpi_barrier(mpi_comm_world, mpi_error_code)
        write(file%unit, pos=file%next_position, iostat=io_status) complete_magic, file%generation, file%directory, file%group_count
        call verify(io_status == 0, file, "write completion footer", io_status)
        call close_indexed_mcp(file)
        call mpi_barrier(mpi_comm_world, mpi_error_code)
        publish_status = int(rename_shard(file%staging_path//c_null_char,file%output_path//c_null_char))
        call verify(publish_status == 0, file, "publish "//file%output_path, publish_status)
        call mpi_barrier(mpi_comm_world, mpi_error_code)
    end subroutine finish_indexed_mcp

    subroutine close_indexed_mcp(file)
        type(indexed_mcp), intent(inout) :: file
        integer :: close_status
        close(file%unit, iostat=close_status)
        call verify(close_status == 0, file, "close shard", close_status)
        file%unit = -1
    end subroutine close_indexed_mcp

    subroutine open_indexed_mcp_reader(file, prefix, maximum_blocks)
        type(indexed_mcp), intent(out) :: file
        character(*), intent(in) :: prefix
        integer, intent(in) :: maximum_blocks
        character(len=8) :: stream_magic
        integer(int32) :: file_layout(size(layout))
        integer(int64) :: header_fields(9), file_size, footer(3), root_shard_identity(8), expected_group_index, &
            expected_data_position, group_directory_byte_count
        integer(int64), allocatable :: root_partitions(:,:)
        character(len=64) :: root_basis_id
        character(len=8), allocatable :: root_block_labels(:)
        integer :: io_status, block_index, channel_index
        integer :: allocation_status
        call check_format(-1)
        file%output_path = trim(prefix)//index_suffix
        open(newunit=file%unit, file=file%output_path, form="unformatted", access="stream", &
            status="old", action="read", iostat=io_status)
        call verify(io_status == 0, file, "open "//file%output_path, io_status)
        read(file%unit, iostat=io_status) stream_magic, file_layout, header_fields, file%generation, file%directory, &
            file%group_count, file%basis_id
        call verify(io_status == 0, file, "read header", io_status)
        call verify(stream_magic == magic .and. all(file_layout == layout), file, "incompatible format, endianness, or label radix")
        call verify(header_fields(1) == mpi_rank .and. header_fields(2) == mpi_process_count, file, "incompatible rank layout")
        call verify(all(header_fields(3:) >= 0) .and. all(header_fields(3:) < huge(0)), file, "invalid header dimensions")
        call verify(header_fields(4) >= 1 .and. header_fields(4) <= maximum_blocks .and. &
            header_fields(5) < orbital_index_radix .and. &
            header_fields(8) > 0 .and. header_fields(8) < orbital_index_radix .and. header_fields(3) <= header_fields(8) .and. &
                header_fields(9) <= 3, &
            file, "invalid basis or interaction metadata")
        file%core_count = int(header_fields(3))
        file%block_count = int(header_fields(4))
        file%max_rank = int(header_fields(5))
        file%electron_count = int(header_fields(6))
        file%csf_count = int(header_fields(7))
        file%orbital_count = int(header_fields(8))
        file%interaction_flags = int(header_fields(9))
        inquire(unit=file%unit, size=file_size, iostat=io_status)
        call verify(io_status == 0, file, "query shard size", io_status)
        call verify(file%directory >= table_end(file) .and. file%directory <= file_size-footer_bytes+1, &
            file, "truncated shard or invalid directory position")
        group_directory_byte_count = file_size-footer_bytes-file%directory+1
        call verify(mod(group_directory_byte_count,mcp_group_directory_bytes) == 0 .and. &
            file%group_count == group_directory_byte_count/mcp_group_directory_bytes, file, &
                "truncated shard or invalid group directory length")
        call allocate_block_tables(file)
        expected_group_index = 1
        expected_data_position = table_end(file)
        do block_index = 1, file%block_count
            read(file%unit, iostat=io_status) file%block_labels(block_index), file%block_sizes(block_index), &
                file%cutoffs(block_index), &
                file%sparse_positions(block_index), file%column_counts(block_index), file%row_counts(block_index), &
                file%first_groups(:,block_index), file%group_counts(:,block_index), file%channel_counts(:,block_index)
            call verify(io_status == 0, file, "read block directory", io_status)
            call verify(file%block_sizes(block_index) > 0 .and. file%block_sizes(block_index) < huge(0) .and. &
                file%cutoffs(block_index) >= 0 .and. file%cutoffs(block_index) <= file%block_sizes(block_index), file, &
                    "invalid block metadata")
            call verify(file%column_counts(block_index) == indexed_column_count(int(file%block_sizes(block_index)),mpi_rank, &
                mpi_process_count) &
                .and. file%row_counts(block_index) >= file%column_counts(block_index) .and. file%row_counts(block_index) < huge(0) &
                .and. file%sparse_positions(block_index) == expected_data_position, file, &
                    "invalid sparse block dimensions or offset")
            call verify(file%column_counts(block_index)+file%row_counts(block_index) <= (file%directory-expected_data_position)/4, &
                file, "sparse block exceeds data region")
            expected_data_position = expected_data_position + 4*(file%column_counts(block_index)+file%row_counts(block_index))
            do channel_index = 1, file%max_rank+2
                call verify(file%first_groups(channel_index,block_index) == expected_group_index .and. &
                    file%group_counts(channel_index,block_index) >= 0 .and. &
                    file%group_counts(channel_index,block_index) <= file%group_count-expected_group_index+1 .and. &
                    file%channel_counts(channel_index,block_index) >= file%group_counts(channel_index,block_index) .and. &
                    file%channel_counts(channel_index,block_index) <= (file%directory-expected_data_position)/contribution_bytes, &
                    file, "invalid channel dimensions or offsets")
                expected_group_index = expected_group_index + file%group_counts(channel_index,block_index)
                expected_data_position = expected_data_position + contribution_bytes*file%channel_counts(channel_index,block_index)
            end do
        end do
        call verify(expected_group_index == file%group_count+1 .and. expected_data_position == file%directory .and. &
            sum(file%block_sizes) == file%csf_count, file, "directory totals do not match shard dimensions")
        read(file%unit, pos=file_size-footer_bytes+1, iostat=io_status) stream_magic, footer
        call verify(io_status == 0, file, "read completion footer", io_status)
        call verify(stream_magic == complete_magic .and. all(footer == [file%generation,file%directory,file%group_count]), &
            file, "incomplete shard or invalid footer")
        ! Rank zero supplies the shared generation, dimensions, basis digest and block partition for comparison.
        root_shard_identity = [file%generation,header_fields(3:)]
        call mpi_bcast(root_shard_identity,size(root_shard_identity),mpi_integer8,0,mpi_comm_world,mpi_error_code)
        call verify(root_shard_identity(1) == file%generation, file, "shards generated by different runs")
        call verify(all(root_shard_identity(2:) == header_fields(3:)), file, "inconsistent metadata across shards")
        root_basis_id = file%basis_id
        call mpi_bcast(root_basis_id,len(root_basis_id),mpi_character,0,mpi_comm_world,mpi_error_code)
        call verify(root_basis_id == file%basis_id, file, "inconsistent basis identifier across shards")
        allocate(root_partitions(2,file%block_count),root_block_labels(file%block_count),stat=allocation_status)
        call verify(allocation_status == 0, file, "allocate shard identity check", allocation_status)
        root_partitions(1,:) = file%block_sizes
        root_partitions(2,:) = file%cutoffs
        root_block_labels = file%block_labels
        call mpi_bcast(root_partitions,size(root_partitions),mpi_integer8,0,mpi_comm_world,mpi_error_code)
        call mpi_bcast(root_block_labels,8*size(root_block_labels),mpi_character,0,mpi_comm_world,mpi_error_code)
        call verify(all(root_partitions(1,:) == file%block_sizes) .and. all(root_partitions(2,:) == file%cutoffs) .and. &
            all(root_block_labels == file%block_labels), file, "inconsistent block partitions across shards")
    end subroutine open_indexed_mcp_reader

    subroutine read_indexed_sparse(file, block, ends, rows)
        type(indexed_mcp), intent(in) :: file
        integer, intent(in) :: block
        integer, intent(out) :: ends(:), rows(:)
        integer :: read_status
        call verify(size(ends,kind=int64) == file%column_counts(block) .and. size(rows,kind=int64) == file%row_counts(block), &
            file, "invalid sparse destination dimensions")
        read(file%unit, pos=file%sparse_positions(block), iostat=read_status) ends, rows
        call verify(read_status == 0, file, "read sparse structure", read_status)
        call check_sparse_structure(ends,rows,file%unit,"spin-angular index")
    end subroutine read_indexed_sparse

    subroutine check_sparse_structure(ends, rows, unit, context)
        integer, intent(in) :: ends(:), rows(:), unit
        character(*), intent(in) :: context
        integer :: local_column_index, preceding_column_end, block_column_index
        preceding_column_end = 0
        do local_column_index = 1, size(ends)
            block_column_index = mpi_rank + 1 + (local_column_index-1)*mpi_process_count
            if (ends(local_column_index) <= preceding_column_end .or. ends(local_column_index) > size(rows)) &
                call fail_input_io_mpi(0,unit,context//" invalid sparse column end")
            if (rows(ends(local_column_index)) /= block_column_index .or. &
                any(rows(preceding_column_end+1:ends(local_column_index)) < 1) .or. &
                any(rows(preceding_column_end+1:ends(local_column_index)) > block_column_index)) call fail_input_io_mpi(0, &
                    unit,context//" invalid sparse row index")
            preceding_column_end = ends(local_column_index)
        end do
        if (preceding_column_end /= size(rows)) call fail_input_io_mpi(0,unit,context//" sparse column ends do not cover all rows")
    end subroutine check_sparse_structure

    subroutine read_indexed_directory(file, index, entries)
        type(indexed_mcp), intent(in) :: file
        integer(int64), intent(in) :: index
        type(mcp_group), intent(out) :: entries(:)
        integer :: read_status
        call verify(index >= 1 .and. index <= file%group_count .and. size(entries) <= file%group_count-index+1, &
            file, "group index outside directory")
        read(file%unit, pos=file%directory+mcp_group_directory_bytes*(index-1), iostat=read_status) entries
        call verify(read_status == 0, file, "read group directory entries", read_status)
    end subroutine read_indexed_directory

    ! Check the next contiguous payload position, ascending packed label and remaining channel count.
    subroutine validate_indexed_group(file, position, available, previous_label, group, one_electron)
        type(indexed_mcp), intent(in) :: file
        integer(int64), intent(in) :: position, available, previous_label
        type(mcp_group), intent(in) :: group
        logical, intent(in) :: one_electron
        integer :: orbitals(4)
        call verify(group%position == position .and. group%count > 0 .and. group%count <= available .and. &
            group%label > previous_label .and. group%label <= huge(0), file, "invalid group position, label, or count")
        call verify(group%bytes == contribution_bytes*group%count, file, "invalid group length")
        call decode_mcp_label(int(group%label),one_electron,orbitals)
        call verify(all(orbitals >= 1) .and. all(orbitals <= file%orbital_count), file, "orbital label outside basis")
    end subroutine validate_indexed_group

    subroutine read_indexed_contributions(file, group, first, columns, positions, coefficients)
        type(indexed_mcp), intent(in) :: file
        type(mcp_group), intent(in) :: group
        integer(int64), intent(in) :: first
        integer, intent(out) :: columns(:), positions(:)
        real(real64), intent(out) :: coefficients(:)
        integer :: read_status, segment_entry_index
        call verify(first >= 1 .and. size(columns) <= group%count-first+1 .and. &
            size(columns) == size(positions) .and. size(columns) == size(coefficients), file, "invalid contribution segment")
        read(file%unit, pos=group%position+contribution_bytes*(first-1), iostat=read_status) &
            (columns(segment_entry_index),positions(segment_entry_index),coefficients(segment_entry_index), &
                segment_entry_index=1,size(columns))
        call verify(read_status == 0, file, "read contribution segment", read_status)
    end subroutine read_indexed_contributions

end module mpi_indexed_mcp
