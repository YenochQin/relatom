add_library(rmcdhf_common STATIC
    angular_group_operations.f90
    angular_contractions.f90
    contraction_budget.f90
    sparse_density.f90
    angular_verification.f90
    angular_potential_replay.f90
    serial_angular_profile.f90
    apply_lagrange_constraints.f90
    apply_off_diagonal_integrals.f90
    build_radial_inhomogeneous_terms.f90
    build_variation_source_term.f90
    calculate_deferred_corrections.f90
    ci_root_phase.f90
    clear_radial_inhomogeneous_terms.f90
    csf_density_matrix_element.f90
    damp_orbital_update.f90
    direct_angular_coefficient.f90
    energy_outside_bounds.f90
    eol_weights.f90
    estimate_orbital_energy.f90
    evaluate_radial_self_consistency.f90
    exchange_angular_coefficient.f90
    find_least_consistent_orbital.f90
    finish_summary.f90
    scf_phase_analysis.f90
    scf_diagnostics.f90
    scf_eta_decomposition.f90
    scf_radial_assessment.f90
    scf_multiplier_pairs.f90
    scf_snapshot.f90
    scf_iteration_output.f90
    scf_report.f90
    integrate_radial_inward.f90
    integrate_radial_outward.f90
    mcdhf_initial_basis.f90
    mcdhf_solver_memory.f90
    orthogonalize_same_kappa_orbitals.f90
    print_radial_wavefunction.f90
    print_scf_results.f90
    rmcdhf_input_summary.f90
    rmcdhf_summary_file.f90
    solve_radial_eigenvalue.f90
    solve_radial_orbital.f90
    radial_trial_control.f90
    scf_cycle_detection.f90
    scf_damping_control.f90
    update_trial_orbital_energy.f90
    write_csf_weights.f90
    write_scf_energies.f90
    write_scf_radial_wavefunctions.f90
)
setup_fortran_modules(rmcdhf_common)
target_link_libraries_Fortran(rmcdhf_common PRIVATE wavefunction_quality core grasp_shared)
install(TARGETS rmcdhf_common DESTINATION lib/)
retire_fortran_modules("rmcdhf_common" basis_csf_parity_interface basis_csf_two_j_plus_one_interface
    orthogonalize_to_more_consistent_orbitals_interface read_al_level_weights_interface)
