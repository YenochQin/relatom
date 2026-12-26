add_executable(mcdhf
    serial_mpi_context.f90
    assemble_orbital_potential_coefficients.f90
    load_csf_basis_data.f90
    configure_debug_output.f90
    assemble_hamiltonian_block.f90
    build_exchange_radial_potential.f90
    build_direct_radial_potential.f90
    check_orbital_damping.f90
    calculate_lagrange_multipliers.f90
    connect_mcp_files.f90
    open_mixing_output.f90
    build_orbital_potential.f90
    read_eol_level_weights.f90
    read_eol_average_options.f90
    read_scf_options.f90
    diagonalize_hamiltonian_block.f90
    solve_hamiltonian_blocks.f90
    update_scf_mixing.f90
    improve_orbital.f90
    run_scf_iterations.f90
    rmcdhf_main.f90
)
target_link_libraries_Fortran(mcdhf PUBLIC rmcdhf_common davidson_eigensolver core relatom_base)
install(TARGETS mcdhf DESTINATION bin/)
