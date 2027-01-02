set(RELATOM_SCF_FACTOR_BYTES "0" CACHE STRING "Experimental SCF factor bytes per rank (0 disables)")
# CMake numeric comparisons lose precision at the int64 boundary.
string(LENGTH "${RELATOM_SCF_FACTOR_BYTES}" factor_digits)
if(NOT RELATOM_SCF_FACTOR_BYTES MATCHES "^(0|[1-9][0-9]*)$" OR factor_digits GREATER 19 OR
   (factor_digits EQUAL 19 AND RELATOM_SCF_FACTOR_BYTES STRGREATER "9223372036854775807"))
    message(FATAL_ERROR "RELATOM_SCF_FACTOR_BYTES must be a nonnegative decimal int64 without leading zeros")
endif()
configure_file(scf_factor_config.f90.in scf_factor_config.f90 @ONLY)

add_library(rmcdhf_common STATIC
    "${CMAKE_CURRENT_BINARY_DIR}/scf_factor_config.f90"
    scf_radial_factors.f90
    scf_iteration_state.f90
    scf_damping_factors.f90
    eol_level_blocks.f90
    orbital_lagrange_multipliers.f90
    block_mean_energies.f90
    symmetry_block_offsets.f90
    scf_radial_potentials.f90
    radial_dirac_workspace.f90
    fixed_orbital_flags.f90
    scf_occupations.f90
    scf_policy.f90
    scf_config.f90
    orbital_multiplier_fields.f90
    orbital_multiplier.f90
    correlation_orbital_flags.f90
    expected_orbital_nodes.f90
    orbital_inversion_flags.f90
    scf_orbital_order.f90
    scf_orthogonality_control.f90
    scf_sweeps.f90
    scf_stopping.f90
    angular_reader_memory.f90
    angular_window_scan.f90
    angular_window_operations.f90
    scf_matrix_diagonal.f90
    angular_group_operations.f90
    potential_index_data.f90
    radial_potential_terms.f90
    potential_group_index.f90
    contraction_groups.f90
    angular_contractions.f90
    contraction_requirements.f90
    contraction_budget.f90
    sparse_density.f90
    potential_cursor_base.f90
    potential_channels.f90
    orbital_potential_terms.f90
    angular_potential_replay.f90
    multiplier_source.f90
    apply_lagrange_constraints.f90
    apply_off_diagonal_integrals.f90
    build_radial_inhomogeneous_terms.f90
    build_variation_source_term.f90
    calculate_deferred_corrections.f90
    ci_root_phase.f90
    clear_radial_inhomogeneous_terms.f90
    csf_density_matrix_element.f90
    orbital_mixture.f90
    damp_orbital_update.f90
    direct_angular_coefficient.f90
    energy_outside_bounds.f90
    eol_weights.f90
    estimate_orbital_energy.f90
    evaluate_radial_self_consistency.f90
    exchange_angular_coefficient.f90
    find_least_consistent_orbital.f90
    finish_summary.f90
    scf_multiplier_pairs.f90
    scf_mixing_values.f90
    scf_level_output.f90
    scf_iteration_output.f90
    scf_issue_output.f90
    scf_job.f90
    scf_report.f90
    radial_tail_system.f90
    integrate_radial_inward.f90
    integrate_radial_outward.f90
    scf_subspace.f90
    scf_eigen_storage.f90
    scf_hamiltonian.f90
    mcdhf_initial_basis.f90
    mcdhf_solver_memory.f90
    kappa_projection.f90
    orthogonalize_same_kappa_orbitals.f90
    print_scf_results.f90
    rmcdhf_input_summary.f90
    rmcdhf_summary_file.f90
    orbital_binding.f90
    solve_radial_eigenvalue.f90
    radial_trial_steps.f90
    solve_radial_orbital.f90
    radial_trial_state.f90
    orbital_trial_selection.f90
    radial_trial_control.f90
    scf_damping_rules.f90
    scf_damping_control.f90
    update_trial_orbital_energy.f90
    write_csf_weights.f90
    write_scf_energies.f90
    write_scf_radial_wavefunctions.f90
)
setup_fortran_modules(rmcdhf_common)
target_link_libraries_Fortran(rmcdhf_common PRIVATE core relatom_base)
install(TARGETS rmcdhf_common DESTINATION lib/)
retire_fortran_modules("rmcdhf_common" basis_csf_parity_interface basis_csf_two_j_plus_one_interface
    orthogonalize_to_more_consistent_orbitals_interface read_al_level_weights_interface)
