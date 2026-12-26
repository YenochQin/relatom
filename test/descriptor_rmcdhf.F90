program descriptor_rmcdhf
   use orbital_csf_basis, only: csf_count, orbital_count, csf_subshell_occupations
   use csf_coupling_data, only: csf_subshell_quantum_codes, csf_angular_codes
   use hamiltonian_symmetry_blocks, only: csf_counts_by_block, symmetry_block_count
   use level_symmetry_metadata, only: packed_block_symmetries, max_symmetry_blocks
   use connect_mcp_files_interface, only: connect_mcp_files
#ifdef DESCRIPTOR_MPI
   use mpi_state, only: mpi_init, mpi_comm_rank, mpi_comm_size, mpi_comm_world, mpi_rank, mpi_process_count, mpi_finalize
   use mpi_mcp_calculation_input, only: angular_shard_path
   use load_csf_basis_data_mpi_interface, only: load_csf_basis_data_mpi
   use mpi_shared_csf_descriptors, only: release_shared_csf
   use csf_quantum_queries, only: shared_csf_occupations, shared_csf_subshell_codes, shared_csf_angular_codes
#else
   use serial_mpi_context, only: mpi_rank, mpi_process_count
   use load_csf_basis_data_interface, only: load_csf_basis_data
#endif
   implicit none (type, external)
   integer :: closed_core_subshell_count, ncore, occupations_unit
   character(len=8) :: labels(max_symmetry_blocks)
   character(len=3) :: rank_text
   character(len=64) :: mcp_prefix, output_path
#ifdef DESCRIPTOR_MPI
   integer :: status
   call mpi_init(status)
   call mpi_comm_rank(mpi_comm_world,mpi_rank,status)
   call mpi_comm_size(mpi_comm_world,mpi_process_count,status)
   write(rank_text,'(I3.3)') mpi_rank
   mcp_prefix=angular_shard_path(".", ".")
#else
   mpi_rank=0
   mpi_process_count=1
   rank_text="000"
   mcp_prefix="rcsf.spin-angular"
#endif
   call connect_mcp_files(closed_core_subshell_count,max_symmetry_blocks,labels,trim(mcp_prefix))
#ifdef DESCRIPTOR_MPI
   call load_csf_basis_data_mpi("rcsf_desc.parquet", closed_core_subshell_count, ncore, labels)
#else
   call load_csf_basis_data("rcsf_desc.parquet", closed_core_subshell_count, ncore, labels)
#endif
   if (ncore /= 1 .or. csf_count /= 10 .or. orbital_count /= 7) error stop "basis dimensions"
   if (symmetry_block_count /= 3 .or. lbound(csf_counts_by_block,1) /= 0) error stop "block bounds"
   if (any(csf_counts_by_block /= [0,5,2,3])) error stop "MCP block lengths overwritten"
   if (any(packed_block_symmetries(:3) /= [1,5,-3])) error stop "block symmetry"
   if (allocated(csf_subshell_quantum_codes) .or. allocated(csf_angular_codes)) &
      error stop "full coupling allocation in RMCDHF"
   output_path="occupations."//rank_text//".bin"
   open(newunit=occupations_unit,file=trim(output_path),access="stream",form="unformatted",status="replace")
#ifdef DESCRIPTOR_MPI
   if (allocated(csf_subshell_occupations) .or. associated(shared_csf_subshell_codes) .or. associated(shared_csf_angular_codes)) &
      error stop "unexpected MPI descriptor allocation in RMCDHF"
   write(occupations_unit) shared_csf_occupations(:orbital_count,:)
   close(occupations_unit)
   call release_shared_csf()
   call mpi_finalize(status)
#else
   write(occupations_unit) csf_subshell_occupations(:orbital_count,:)
   close(occupations_unit)
#endif
   print *, "PASS RMCDHF descriptor contract"
end program descriptor_rmcdhf
