add_executable(mcdhf_mpi
    rmcdhf_mcp_io.f90
    mcp_density_contractions.f90
    assemble_orbital_potential_coefficients.f90
    build_exchange_radial_potential.f90
    build_direct_radial_potential.f90
    build_orbital_potential_mpi.f90
    check_orbital_damping.f90
    read_eol_level_weights.f90
    read_eol_average_options_mpi.f90
    read_scf_options_mpi.f90
    calculate_lagrange_multipliers_mpi.f90
    scf_phase_probe_mpi.f90
    improve_orbital_mpi.f90
    update_scf_mixing_mpi.f90
    load_csf_basis_data_mpi.f90
    configure_debug_output.f90
    configure_debug_output_mpi.f90
    assemble_hamiltonian_block.f90
    connect_mcp_files.f90
    open_mixing_output.f90
    diagonalize_hamiltonian_block_mpi.f90
    solve_hamiltonian_blocks_mpi.f90
    run_scf_iterations_mpi.f90
    rmcdhf_mpi_main.f90
)
target_link_libraries_Fortran(mcdhf_mpi PUBLIC rmcdhf_common mpi_module davidson_eigensolver core grasp_shared)
install(TARGETS mcdhf_mpi DESTINATION bin/)
