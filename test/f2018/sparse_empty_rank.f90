! One global column, with all ranks participating in collective metadata validation.
program sparse_empty_rank
    use iso_fortran_env, only: int64
    use angular_sparse_storage, only: angular_sparse_header, angular_sparse_block, write_angular_sparse_file
    use angular_reader, only: angular_dataset, angular_threshold
    use mpi_mcp_calculation_input, only: open_angular_shards, angular_shard_path
    use grasp_parameters, only: orbital_index_radix
    use mpi_state, only: mpi_rank, mpi_process_count, mpi_comm_world, mpi_init, mpi_comm_rank, mpi_comm_size, mpi_finalize
    implicit none (type, external)
    type(angular_sparse_header) :: header
    type(angular_sparse_block) :: block
    type(angular_dataset) :: shard
    integer :: status, owned
    character(512) :: message
    character(:), allocatable :: path

    call mpi_init(status)
    call mpi_comm_rank(mpi_comm_world,mpi_rank,status)
    call mpi_comm_size(mpi_comm_world,mpi_process_count,status)
    path = angular_shard_path(".",".")
    owned = merge(1,0,mpi_rank == 0)
    header%basis_sha256 = repeat("b",64)
    header%rank = mpi_rank
    header%rank_count = mpi_process_count
    header%orbital_radix = orbital_index_radix
    header%orbital_count = 1
    header%electron_count = 2
    header%csf_count = 1
    header%block_count = 1
    header%segment_capacity = 1
    header%order_kind = 1
    header%max_multipole_rank = 1
    header%angular_convention = 1
    header%cutoff = angular_threshold
    block%parity = 1
    block%csf_count = 1
    block%local_columns = owned
    block%sparse_positions = owned
    allocate(block%column_ends(owned+1),block%row_indices(owned),block%labels(0),block%positions(0),block%coefficients(0))
    block%column_ends = 0
    block%column_ends(owned+1) = owned
    block%row_indices = 1
    block%channel_offsets = [0_int64,0_int64,0_int64,0_int64]
    block%group_offsets = [0_int64]
    call write_angular_sparse_file(path,header,[block],status,message)
    if (status /= 0) error stop trim(message)
    call open_angular_shards(shard,path,1)
    call shard%select_block(1)
    if (shard%current%sparse_positions /= owned .or. any(shard%current%column_ends /= block%column_ends) .or. &
        any(shard%current%row_indices /= 1)) error stop "sparse ownership"
    call shard%close()
    call mpi_finalize(status)
end program
