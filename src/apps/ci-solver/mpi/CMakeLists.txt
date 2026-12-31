add_executable(ci-solver_mpi
    ci_restart_rows.f90
    multiply_sparse_hamiltonian.f90
    tabulate_breit_integrals_1_mpi.f90
    tabulate_breit_integrals_2_mpi.f90
    tabulate_slater_integrals_mpi.f90
    read_ci_options.f90
    initialize_dense_eigenvectors.f90
    initialize_sparse_eigenvectors.f90
    read_ci_mixing_coefficients_mpi.f90
    read_ci_restart.f90
    multiply_restart_hamiltonian.f90
    ci_block_solution.f90
    diagonalize_hamiltonian_block.f90
    tabulate_self_energy_integrals.f90
    open_mixing_output_mpi.f90
    connect_ci_restart_file.f90
    open_summary_file.f90
    write_input_summary.f90
    assemble_hamiltonian_block.f90
    ci_assembly.f90
    assemble_ci_matrix.f90
    assemble_ci_matrix_from_restart.f90
    solve_hamiltonian_blocks.f90
    rci_mpi_main.f90
)
target_sources(ci-solver_mpi PRIVATE $<TARGET_OBJECTS:rci_breit_collector>)
target_link_libraries_Fortran(ci-solver_mpi PUBLIC rci_common mpi_module spin_angular breit_angular_support davidson_eigensolver core relatom_base)
install(TARGETS ci-solver_mpi DESTINATION bin/)
