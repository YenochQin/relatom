! Exercise bounded group reads, exact bits, empty ranks and 64-bit positions without a large matrix.
program indexed_mcp_roundtrip
    use iso_fortran_env, only: int64, real64
    use angular_columns, only: sparse_columns
    use coefficient_staging, only: coefficient_channel, initialize_channels, seal_channels
    use mcp_generation_options, only: mcp_temporary_units
    use native_lbl_reuse, only: reuse_source
    use sort_mcp_coefficients_interface, only: sort_mcp_coefficients
    use mpi_indexed_mcp, only: finish_indexed_columns
    use grasp_parameters, only: orbital_index_radix
    use mpi_state, only: mpi_init, mpi_finalize, mpi_rank, mpi_process_count, mpi_comm_rank, mpi_comm_size, mpi_comm_world
    use mpi_indexed_mcp, only: indexed_mcp, mcp_group, mcp_segment_size, open_indexed_mcp_writer, finish_indexed_mcp, &
        open_indexed_mcp_reader, write_indexed_sparse, start_indexed_channel, write_indexed_group, close_indexed_mcp, &
        read_indexed_sparse, read_indexed_directory, validate_indexed_group, read_indexed_contributions, contribution_bytes
    use write_mcp_sparsity_summary_mpi_interface, only: write_mcp_sparsity_summary_mpi
    implicit none (type, external)
    integer, parameter :: label = orbital_index_radix + 1
    integer, parameter :: entries = mcp_segment_size + 1
    integer :: status, i, columns, unused_columns(1), values_positions(1), segment_columns(mcp_segment_size), &
        segment_positions(mcp_segment_size)
    integer, allocatable :: indices(:), ends(:), rows(:)
    real(real64), allocatable :: weights(:)
    real(real64) :: last_value(1), segment_values(mcp_segment_size)
    integer(int64) :: position
    character(len=32) :: scenario, prefix
    type(indexed_mcp) :: file
    type(sparse_columns) :: structure
    type(coefficient_channel) :: buffers(31:32)
    type(reuse_source) :: reuse
    integer :: channel, groups, count, packed, scratch
    real(real64) :: value
    type(mcp_group) :: group(1)

    call mpi_init(status)
    call mpi_comm_rank(mpi_comm_world,mpi_rank,status)
    call mpi_comm_size(mpi_comm_world,mpi_process_count,status)
    call get_command_argument(1,scenario)
    write(prefix,'(A,I0)') "probe-",mpi_rank
    select case (trim(scenario))
    case ("legacy-sort", "batch-sort", "memory-sort")
        call open_indexed_mcp_writer(file,prefix,0,0,2,2,[1],["   0+   "],[0],0,repeat("a",64))
        columns = merge(1,0,mpi_rank==0)
        call structure%initialize(1,mpi_rank,mpi_process_count,1,1,file%unit,file%next_position)
        if (columns == 1) call structure%append(1,1,1)
        call structure%finish(columns)
        call finish_indexed_columns(file,1,structure%ends,structure%count)
        allocate(mcp_temporary_units(31:32))
        call initialize_channels(buffers,prefix,mpi_rank,1,merge(3,32,scenario=="batch-sort"))
        do channel = 31, 32
            open(newunit=scratch,status="scratch",form="unformatted")
            mcp_temporary_units(channel) = scratch
            write(scratch) "MCP",1
            do i = 1, 17*columns
                packed = label + mod(i,2)
                if (channel == 32) packed = label*orbital_index_radix**2 + packed
                value = merge(-0.0_real64,real(i,real64),mod(i,3)==0)
                write(scratch) 1,1,packed,value
                call buffers(channel)%append(1,1,packed,value)
            end do
            rewind(scratch)
        end do
        call seal_channels(buffers)
        do channel = 31, 32
            count = 17*columns
            if (scenario == "legacy-sort") then
                call sort_mcp_coefficients(channel,count,groups,.false.,1,file,reuse)
            else
                call sort_mcp_coefficients(channel,count,groups,.false.,1,file,reuse,buffers(channel))
            end if
            close(mcp_temporary_units(channel))
            if (groups /= 2*columns) error stop "sorted group count"
        end do
        call finish_indexed_mcp(file)
    case ("roundtrip","direct")
        call open_indexed_mcp_writer(file,prefix,0,0,2,2,[1],["   0+   "],[0],0,repeat("a",64))
        columns = merge(1,0,mpi_rank==0)
        allocate(ends(columns),rows(columns))
        if (columns > 0) then
            ends = 1
            rows = 1
        end if
        if (scenario == "direct") then
            call structure%initialize(1,mpi_rank,mpi_process_count,1,1,file%unit,file%next_position)
            if (columns == 1) call structure%append(1,1,1)
            call structure%finish(columns)
            call finish_indexed_columns(file,1,structure%ends,structure%count)
        else
            call write_indexed_sparse(file,1,ends,rows)
        end if
        call start_indexed_channel(file,1)
        if (mpi_rank == 0) then
            allocate(indices(entries),weights(entries))
            indices = 1
            do i = 1, entries
                weights(i) = transfer(int(z'3ff0000000000000',int64)+i,0.0_real64)
            end do
            call write_indexed_group(file,label,indices,indices,weights)
            call write_indexed_group(file,label+1,indices(:1),indices(:1),weights(:1))
        end if
        call start_indexed_channel(file,2)
        call finish_indexed_mcp(file)

        call open_indexed_mcp_reader(file,prefix,1)
        call read_indexed_sparse(file,1,ends,rows)
        if (any(ends /= 1) .or. any(rows /= 1)) error stop "sparse round-trip"
        if (any(file%group_counts(2,:) /= 0)) error stop "empty channel"
        if (mpi_rank == 0) then
            if (file%group_counts(1,1) /= 2) error stop "channel group count"
            position = file%sparse_positions(1) + 8
            call read_indexed_directory(file,1_int64,group)
            call validate_indexed_group(file,position,int(entries+1,int64),0_int64,group(1),.true.)
            if (group(1)%count /= entries) error stop "group count"
            call read_indexed_contributions(file,group(1),1_int64,segment_columns,segment_positions,segment_values)
            if (any(segment_columns /= 1) .or. any(segment_positions /= 1)) error stop "group indices"
            if (any(transfer(segment_values,[0_int64],mcp_segment_size) /= &
                transfer(weights(:mcp_segment_size),[0_int64],mcp_segment_size))) error stop "group bits"
            call read_indexed_contributions(file,group(1),int(entries,int64),unused_columns,values_positions,last_value)
            if (transfer(last_value(1),0_int64) /= transfer(weights(entries),0_int64)) error stop "trailing segment bits"
        else
            if (file%group_count /= 0 .or. file%row_counts(1) /= 0) error stop "empty rank has data"
        end if
        call close_indexed_mcp(file)
    case ("large-offset")
        call open_indexed_mcp_reader(file,prefix,1)
        if (mpi_rank == 0) then
            position = file%sparse_positions(1) + 8 + contribution_bytes*(file%channel_counts(1,1)-1)
            if (position <= huge(0)) error stop "large-offset fixture below limit"
            call read_indexed_directory(file,2_int64,group)
            call validate_indexed_group(file,position,1_int64,int(label,int64),group(1),.true.)
            call read_indexed_contributions(file,group(1),1_int64,unused_columns,values_positions,last_value)
            if (transfer(last_value(1),0_int64) /= int(z'3ff0000000000001',int64)) error stop "64-bit offset read"
        end if
        call close_indexed_mcp(file)
    case ("sparsity-count")
        call write_mcp_sparsity_summary_mpi(.false.,1500000000,100000,12)
    case default
        error stop "unknown round-trip scenario"
    end select
    call mpi_finalize(status)
end program indexed_mcp_roundtrip
