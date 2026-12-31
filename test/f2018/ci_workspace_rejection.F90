! Exercise the production selection-to-file path with a valid header and an unaddressable workspace.
program ci_workspace_rejection
#ifdef CI_MPI
    use mpi_application_config, only: load_config => load_mpi_config
    use solver_dimensions, only: read_options => read_davidson_options
    use mpi_state, only: mpi_init, mpi_finalize, mpi_comm_rank, mpi_comm_size, mpi_comm_world, mpi_rank, mpi_process_count
    use open_mixing_output_mpi_interface, only: open_output => open_mixing_output_mpi
#else
    use application_config, only: load_config
    use solver_dimensions, only: read_options => read_davidson_options
    use open_mixing_output_interface, only: open_output => open_mixing_output
#endif
    use solver_dimensions, only: davidson_options
    use csf_descriptor_reader, only: loaded_csf_basis_id
    use atomic_calculation_state, only: electron_count
    use orbital_csf_basis, only: orbital_count
    use hamiltonian_symmetry_blocks, only: symmetry_block_count, csf_counts_by_block
    use level_symmetry_metadata, only: packed_block_symmetries
    implicit none (type, external)
    type(davidson_options) :: options

#ifdef CI_MPI
    integer :: status

    call mpi_init(status)
    call mpi_comm_rank(mpi_comm_world,mpi_rank,status)
    call mpi_comm_size(mpi_comm_world,mpi_process_count,status)
#endif
    call load_config("ci-solver")
    loaded_csf_basis_id = repeat("a",64)
    electron_count = 2
    orbital_count = 20
    symmetry_block_count = 1
    allocate(csf_counts_by_block(1))
    call read_options(options)
    csf_counts_by_block = merge(10737313,7669439,options%extra_subspace_columns==40)
    packed_block_symmetries(1) = 1
    call open_output("boundary",["0+      "],options)
#ifdef CI_MPI
    call mpi_finalize(status)
#endif
    error stop "unexpectedly opened mixing output"
end program ci_workspace_rejection
