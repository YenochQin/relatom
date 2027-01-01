! Generate and publish one verified ANG-CSFS shard per MPI rank.
program rangular_mpi_main
    use config_file, only: report_angular_identity
    use angular_mpi_run
    use mpi_utilities, only: finish_mpi_application
    use mpi_state, only: mpi_rank
    use mpi_shared_csf_descriptors, only: allocate_shared_csf
    use rangular_mpi_input, only: load_mpi_angular_block
    use mcp_angular_coefficients_mpi, only: compute_spin_angular_coefficients_mpi
    use hamiltonian_symmetry_blocks, only: symmetry_block_count
    use orbital_csf_basis, only: csf_count
    implicit none (type, external)
    type(distributed_run) :: run
    integer :: block

    if (report_angular_identity()) stop
    call start_run(run)
    call read_header(run)
    call prepare_generation(run)
    do block=1,symmetry_block_count
        call select_block(run,block)
        call allocate_shared_csf(csf_count)
        call load_mpi_angular_block(run%input,block)
        call select_parent(run,block)
        call compute_spin_angular_coefficients_mpi(block,run%output,run%reuse,run%domain,run%policy)
    end do
    call finish_generation(run)

    call run%output%prepare_completion()
    call wait_for_shards("Prepare angular shards")
    call run%output%finish()
    call wait_for_shards("Complete angular shards")
    call run%output%publish()
    call wait_for_shards("Publish angular shards")
    call verify(run)
    call wait_for_shards("Verify published angular shards")

    call finish_output(run)
    call list_outputs(run)
    call finish_mpi_application(mpi_rank,run%started)
end program rangular_mpi_main
