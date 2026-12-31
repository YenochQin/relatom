! Generate sparse Hamiltonian structure and angular coefficients for serial MCDHF.
program rangular_main
    use application_config, only: load_config, cfg_int
    use angular_serial_run
    use rangular_input, only: load_angular_block, close_angular_input
    use mcp_angular_coefficients, only: compute_spin_angular_coefficients
    use hamiltonian_symmetry_blocks, only: symmetry_block_count
    use run_timer, only: finish_run_timer
    implicit none (type, external)
    type(serial_run) :: run
    integer :: cache_mib,block,status

    call load_config("spin-angular")
    cache_mib = cfg_int("reuse_cache_mib")
    call configure_serial(run,cache_mib)
    call select_state(run)
    call read_header(run)
    call prepare_generation(run)
    do block=1,symmetry_block_count
        call select_block(run,block)
        call allocate_descriptors(status)
        call check_allocation(status,block)
        call load_angular_block(run%input,block)
        call compute_spin_angular_coefficients(block,run%output)
    end do
    call publish(run)
    call verify(run)
    call close_angular_input(run%input)
    call finish_output(run)
    call finish_run_timer(run%started)
end program rangular_main
