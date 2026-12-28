! One global column, with all ranks participating in collective metadata validation.
program sparse_empty_rank
    use iso_fortran_env, only: int64
    use angular_output, only: angular_writer, angular_parent
    use angular_window_prefix, only: import_window_prefix
    use angular_sort_budget, only: slot_bytes
    use angular_columns, only: sparse_columns
    use angular_window_writer, only: window_builder
    use angular_reader, only: angular_dataset
    use mpi_mcp_calculation_input, only: open_angular_shards, angular_shard_path
    use mpi_state, only: mpi_rank, mpi_process_count, mpi_comm_world, mpi_init, mpi_comm_rank, mpi_comm_size, mpi_finalize
    implicit none (type, external)
    type(angular_writer) :: writer
    type(angular_parent) :: parent
    integer(int64) :: grant
    type(sparse_columns) :: columns
    type(window_builder) :: tiles
    type(angular_dataset) :: shard
    integer :: status, owned
    character(:), allocatable :: path

    call mpi_init(status)
    call mpi_comm_rank(mpi_comm_world,mpi_rank,status)
    call mpi_comm_size(mpi_comm_world,mpi_process_count,status)
    path = angular_shard_path(".",".")
    owned = merge(1,0,mpi_rank == 0)
    call writer%open(path,mpi_rank,mpi_process_count,42_int64,0,1,2,1,[1],0,repeat("b",64))
    call writer%begin_block(1,1,1,0)
    call tiles%start(writer%header,writer%current,1,1048576_int64,columns,writer%stream)
    if (owned == 1) call columns%append(1,1,1)
    call columns%finish(owned)
    call tiles%finish(writer%header,writer%current,columns,writer%stream,writer%staging_path,writer%labels)
    call writer%close_block()
    call writer%prepare_completion()
    call writer%finish()
    call writer%publish()
    ! Reuse the sole column with the minimum generation grant on empty ranks.
    parent%block = 1
    parent%orbitals = [1]
    call open_angular_shards(parent%dataset,path,1)
    path = path//".next"
    call writer%open(path,mpi_rank,mpi_process_count,43_int64,0,1,2,1,[1],0,repeat("b",64))
    call writer%begin_block(1,1,1,0)
    grant = merge(4194304_int64,slot_bytes(3),owned==1)
    call tiles%start(writer%header,writer%current,1,grant,columns,writer%stream)
    call import_window_prefix(tiles,writer,parent,columns)
    call parent%dataset%close()
    call columns%finish(owned)
    call tiles%finish(writer%header,writer%current,columns,writer%stream,writer%staging_path,writer%labels)
    call writer%close_block()
    call writer%prepare_completion()
    call writer%finish()
    call writer%publish()
    call open_angular_shards(shard,path,1)
    call shard%select_block(1)
    if (shard%current%sparse_positions /= owned .or. any(shard%current%column_ends /= [0,columns%ends]) .or. &
        any(shard%current%row_indices /= 1)) error stop "sparse ownership"
    call shard%close()
    call columns%release()
    call mpi_finalize(status)
end program
