# Module files left in the former build and install directories after a source move.
function(retire_fortran_modules former_targets)
    foreach(target IN LISTS former_targets)
        foreach(module_name IN LISTS ARGN)
            file(REMOVE "${Fortran_MODULE_DIRECTORY_root}/${target}/${module_name}.mod")
            install(CODE "file(REMOVE \"\$ENV{DESTDIR}\${CMAKE_INSTALL_PREFIX}/lib/${target}/${module_name}.mod\")")
        endforeach()
    endforeach()
endfunction()

# Former module names shortened to avoid ifx global symbol truncation.
retire_fortran_modules("breit_angular_support" breit_radial_integral_coefficients)
retire_fortran_modules("spin_angular"
    jj_reduced_w_j_seven_halves_higher_ranks single_transfer_with_spectator_shell
    two_electron_single_transfer two_electron_unchanged_occupations
)
retire_fortran_modules("biorthogonal_common" write_transformed_radial_wavefunctions_interface)
retire_fortran_modules("rci_common"
    fullerton_rinker_k_function_interface fullerton_rinker_l_function_interface
    klarsfeld_maquet_self_energy_factor_interface
)
retire_fortran_modules("mcdhf;mcdhf_mpi;test.mcp_io_mcdhf" assemble_orbital_potential_coefficients_interface)
retire_fortran_modules("spin-angular" compute_mcp_angular_coefficients_interface)
retire_fortran_modules("spin-angular_mpi" compute_mcp_angular_coefficients_mpi_interface)
retire_fortran_modules("hyperfine_mpi" calculate_hyperfine_matrix_elements_mpi_interface)
retire_fortran_modules("isotope;isotope_mpi" calculate_seltzer_field_shift_factors_interface)
retire_fortran_modules("isotope_mpi"
    calculate_seltzer_field_shift_factors_mpi_interface read_seltzer_field_shift_factors_mpi_interface
)
retire_fortran_modules("wfn-estimator" write_initial_wavefunction_summary_interface)

function(retire_transition_modules)
    retire_fortran_modules("rtransition;rtransition_phase;transition_serial;rtransition_mpi"
        load_final_lsj_labels_interface load_initial_lsj_labels_interface write_lsj_transition_probability_interface
    )
    retire_fortran_modules("transition_common"
        resize_transition_label_arrays_interface resize_transition_coefficient_arrays_interface
        resize_transition_matrix_arrays_interface transition_off_diagonal_flags
        write_lsj_transition_probability_interface load_final_lsj_labels_interface load_initial_lsj_labels_interface
        transition_input_summary transition_lsj_label_reader transition_lsj_labels transition_lsj_probability
        transition_spectral_format check_transition_mixing_coefficients_interface
        right_csf_intermediate_coupling_interface right_csf_parity_interface right_csf_subshell_occupation_interface
        right_csf_subshell_quantum_number_interface right_csf_two_j_plus_one_interface
    )
    retire_fortran_modules("transition_serial" write_transition_level_energies_interface
        open_transition_angular_cache_interface read_transition_angular_coefficients_interface
        write_transition_angular_coefficients_interface write_transition_csf_weights_interface
    )
endfunction()

# Application-local modules can have the same names as live modules in other targets.
retire_fortran_modules("ci-solver" electron_screening_factor_interface)
retire_fortran_modules("hyperfine;hyperfine_mpi" write_hyperfine_energies_interface)
retire_fortran_modules("isotope" write_input_summary_interface)
retire_fortran_modules("isotope;isotope_mpi" write_level_energies_interface)
retire_fortran_modules("mcdhf" read_al_average_options_interface write_hamiltonian_records_interface)
retire_fortran_modules("mcdhf_mpi" read_al_average_options_mpi_interface write_hamiltonian_records_mpi_interface)

# Plan 0007, step 3.
retire_fortran_modules("biorthtransform;biorthtransform_mpi"
    build_subshell_transformation_matrix_interface combine_upper_lower_factors_interface combine_vectors_interface
    copy_state_csf_data_interface copy_vector_interface factor_lower_upper_interface fill_vector_interface
    final_state_radial_integral_interface find_integer_extremum_interface initial_state_radial_integral_interface
    interpolate_final_orbital_interface interpolate_initial_orbital_interface invert_banded_matrix_interface
    invert_dense_submatrix_interface multiply_submatrices_interface print_matrix_symmetry_interface
    scale_vector_interface sum_integer_vector_interface transpose_matrix_interface vector_inner_product_interface
    write_matrix_interface write_transformed_radial_wavefunctions_interface
)
retire_fortran_modules("core"
    biorthogonal_angular_cache transition_angular_cache
)
retire_fortran_modules("grasp_shared"
    angular_coefficient_channels biorthogonal_orbital_order biorthogonal_orbital_rotations
    biorthogonal_subshell_mapping mcp_coefficient_storage mcp_generation_options transition_lsj_labels
    transition_output_cutoff
)
retire_fortran_modules("rangular;rangular_mpi"
    locate_mcp_restart_position_interface open_summary_file_interface rangular_profile
)
retire_fortran_modules("rangular;rangular_mpi;rtransition;rtransition_mpi"
    write_input_summary_interface
)
retire_fortran_modules("rtransition;rtransition_mpi;rtransition_phase"
    write_transition_probability_interface
    build_transition_bessel_functions_interface check_transition_mixing_coefficients_interface
    map_merged_orbitals_interface read_transition_mixing_coefficients_interface
    resize_transition_coefficient_arrays_interface resize_transition_integral_arrays_interface
    resize_transition_label_arrays_interface resize_transition_matrix_arrays_interface
    right_csf_intermediate_coupling_interface right_csf_parity_interface right_csf_subshell_occupation_interface
    right_csf_subshell_quantum_number_interface right_csf_two_j_plus_one_interface
    single_particle_transition_element_interface
)
retire_fortran_modules("rtransition;rtransition_phase"
    calculate_oscillator_strengths_interface write_input_summary_interface
    calculate_biorthogonal_overlap_interface load_final_transition_basis_interface load_initial_transition_basis_interface
    merge_transition_basis_records_interface merge_transition_csf_bases_interface
    open_transition_angular_cache_interface read_final_radial_wavefunctions_interface
    read_initial_radial_wavefunctions_interface read_multipole_options_interface
    read_transition_angular_coefficients_interface read_transition_options_interface
    sort_transition_angular_coefficients_interface
    write_transition_angular_coefficients_interface write_transition_csf_weights_interface
    write_transition_level_energies_interface
)

# Plan 0007, step 4.
retire_fortran_modules("core"
    orbital_multiplier rci_restart_records
)
retire_fortran_modules("grasp_shared"
    breit_bessel_cache_keys breit_core_occupations breit_integral_tables breit_rank_offsets coulomb_integral_table
    coulomb_rank_offsets distributed_slater_integrals hydrogenic_radial_components kinetic_energy_integral_table
    nuclear_charge_distribution qed_orbital_cutoffs rci_matrix_file_position rci_prerun_settings
    scf_previous_eigenvectors vacuum_polarization_integral_table vinti_integral_table
)
retire_fortran_modules("rci;rci_mpi"
    accumulate_closed_shell_breit_interface breit_radial_integral_1_interface breit_radial_integral_2_interface
    breit_radial_integral_3_interface breit_radial_integral_4_interface breit_radial_integral_5_interface
    breit_radial_integral_6_interface breit_radial_integral_interface build_breit_bessel_kernels_interface
    build_fourth_order_vacuum_polarization_interface build_nuclear_charge_distribution_interface
    build_qed_self_energy_interface build_second_order_vacuum_polarization_interface
    build_vacuum_polarization_interface calculate_vacuum_polarization_integral_interface
    calculate_vinti_integral_interface ci_restart_units configure_ci_debug_output_interface
    coulomb_radial_integral_interface evaluate_breit_hartree_z_interface find_breit_integral_index_interface
    fullerton_rinker_k_function_interface fullerton_rinker_l_function_interface hydrogenic_radial_overlap_interface
    hydrogenic_self_energy_factor_interface kinetic_energy_integral_interface
    klarsfeld_maquet_self_energy_factor_interface lookup_breit_radial_integral_interface lookup_slater_integral_interface
    mohr_self_energy_factor_interface one_electron_integral_interface prepare_correction_integral_tables_interface
    radial_density_ratio_interface read_ci_level_selection_interface reduce_sparse_matrix_product_interface
    satisfies_breit_group1_triangle_interface satisfies_breit_group2_triangle_interface
    satisfies_coulomb_triangle_interface tabulate_breit_integrals_1_interface tabulate_breit_integrals_2_interface
    tabulate_slater_integrals_interface transverse_radial_integral_interface vacuum_polarization_integral_interface
    write_hamiltonian_records_interface write_level_energies_interface
)
retire_fortran_modules("rmcdhf;rmcdhf_mpi"
    apply_lagrange_constraints_interface apply_off_diagonal_integrals_interface basis_csf_parity_interface
    basis_csf_two_j_plus_one_interface build_radial_inhomogeneous_terms_interface
    build_variation_source_term_interface calculate_deferred_corrections_interface
    clear_radial_inhomogeneous_terms_interface csf_density_matrix_element_interface damp_orbital_update_interface
    direct_angular_coefficient_interface energy_outside_bounds_interface estimate_orbital_energy_interface
    evaluate_radial_self_consistency_interface exchange_angular_coefficient_interface
    find_least_consistent_orbital_interface finish_summary_interface integrate_radial_inward_interface
    integrate_radial_outward_interface open_summary_file_interface orthogonalize_same_kappa_orbitals_interface
    orthogonalize_to_more_consistent_orbitals_interface print_radial_wavefunction_interface
    print_scf_results_interface read_al_level_weights_interface solve_radial_eigenvalue_interface solve_radial_orbital_interface
    update_trial_orbital_energy_interface write_csf_weights_interface write_input_summary_interface
    write_scf_energies_interface write_scf_radial_wavefunctions_interface
)

# The serial and MPI readers and sorters now live in the family libraries.
retire_fortran_modules("biorthtransform;biorthtransform_mpi"
    read_final_radial_wavefunctions_interface read_initial_radial_wavefunctions_interface sort_biorthogonal_mcp_interface
)
retire_fortran_modules("rtransition_mpi"
    calculate_oscillator_strengths_interface open_transition_angular_cache_interface
    read_transition_angular_coefficients_interface write_transition_angular_coefficients_interface
    write_transition_csf_weights_interface write_transition_level_energies_interface
    read_final_radial_wavefunctions_interface read_initial_radial_wavefunctions_interface sort_transition_angular_coefficients_interface
)

# Installed archive names and module lists are part of the public Fortran interface.
# Only retire files owned by this suite. Other libraries can share the prefix.
function(retire_static_library name)
    set(archive "${CMAKE_STATIC_LIBRARY_PREFIX}${name}${CMAKE_STATIC_LIBRARY_SUFFIX}")
    file(REMOVE "${PROJECT_BINARY_DIR}/lib/${archive}")
    install(CODE "file(REMOVE \"\$ENV{DESTDIR}\${CMAKE_INSTALL_PREFIX}/lib/${archive}\")")
    retire_fortran_modules("${name}" ${ARGN})
endfunction()

# Plan 0037. Last published interfaces under the former library names.
retire_static_library(grasp_shared
    active_symmetry_block angular_coefficient_buffer_state angular_recoupling_backup angular_symmetry_labels
    atomic_calculation_state bessel_function_workspace biorthogonal_orbital_sets biorthogonal_subshell_layout
    biorthogonal_transition_selection blas_lapack_interfaces block_mean_energies breit_frequency_scale cal_constants
    calculation_file_units calculation_input_defaults closed_core_subshells correlation_orbital_flags
    csf_block_cutoffs csf_coupling_data csf_pair_angular_state debug_output_settings eigenstate_expansions
    expected_orbital_nodes first_order_csf_cutoffs fixed_orbital_flags grasp_parameters hamiltonian_correction_flags
    hamiltonian_symmetry_blocks high_j_subshell_term_data hydrogenic_screening initial_orbital_selection
    initial_orbital_source input_error_handling isotope_properties jj_reduced_coefficients jj_reduced_coefficients_11
    jj_reduced_coefficients_9 jj_tensor_coupling_tables level_symmetry_metadata log_factorial_cache
    ls_jj_subshell_terms mcp_file_metadata nuclear_model_parameters_state nuclear_potential_state numeric_constants
    orbital_csf_basis orbital_inversion_flags orbital_lagrange_multipliers radial_derivative_stencil
    radial_difference_coefficients radial_dirac_workspace radial_grid_state radial_node_count_settings
    radial_quadrature_weights radial_quadrature_workspace radial_status radial_stepping_coefficients
    radial_wavefunctions rmcdhf_mcp_options scf_damping_factors scf_iteration_state scf_orbital_order
    scf_orthogonality_control scf_policy scf_radial_potentials scf_stopping selected_level_indices
    sparse_hamiltonian_storage subshell_term_multiplicities symmetry_block_offsets transition_basis_blocks
    transition_block_indices transition_matrix_workspace transition_off_diagonal_flags
)
retire_static_library(wavefunction_quality
    radial_equation_defects quality_report_format radial_grid_identification
    radial_snapshot_inspection mixing_snapshot_inspection
)

# Upgrades from intermediate Plan 0037 builds.
retire_fortran_modules("relatom_base"
    active_symmetry_block angular_recoupling_backup bessel_function_workspace biorthogonal_subshell_layout
    biorthogonal_transition_selection block_mean_energies breit_frequency_scale closed_core_subshells
    correlation_orbital_flags csf_block_cutoffs expected_orbital_nodes fixed_orbital_flags hamiltonian_correction_flags
    high_j_subshell_term_data hydrogenic_screening initial_orbital_selection initial_orbital_source
    jj_reduced_coefficients jj_reduced_coefficients_11 jj_reduced_coefficients_9 jj_tensor_coupling_tables
    log_factorial_cache ls_jj_subshell_terms mcp_file_metadata orbital_inversion_flags orbital_lagrange_multipliers
    radial_derivative_stencil radial_difference_coefficients radial_dirac_workspace radial_node_count_settings
    radial_quadrature_weights radial_status radial_stepping_coefficients rmcdhf_mcp_options scf_damping_factors
    scf_iteration_state scf_orbital_order scf_orthogonality_control scf_policy scf_radial_potentials scf_stopping
    subshell_term_multiplicities symmetry_block_offsets transition_basis_blocks transition_block_indices
    transition_matrix_workspace transition_off_diagonal_flags
)

# The fixed constants now have a single provider in relatom_base.
retire_fortran_modules("core;observed/core_observed" physical_constants physical_constants_initialization)

# Output-only modules now live in the non-installed diagnostic build.
# Keep old target directories from shadowing the current interfaces.
retire_fortran_modules("core" radial_ascii_plot yes_no_input energy_level_input)
retire_fortran_modules("mpi_module" mpi_davidson_checks)
retire_fortran_modules("biorthogonal_common"
    biorthogonal_profile print_matrix_symmetry_interface write_matrix_interface
    combine_vectors_interface find_integer_extremum_interface
)
retire_fortran_modules("biorthtransform;biorthtransform_mpi"
    calculate_orbital_overlap_matrix_interface calculate_subshell_overlap_interface transform_orbital_sets_interface
)
retire_fortran_modules("rci_common" configure_ci_debug_output_interface)
retire_fortran_modules("rmcdhf_common"
    scf_phase_analysis scf_cycle_detection scf_eta_decomposition print_radial_wavefunction_interface
    potential_index_profile radial_equation_defects scf_diagnostics scf_radial_assessment
    serial_angular_profile scf_snapshot angular_verification
)
retire_fortran_modules("mcdhf_mpi" configure_debug_output_mpi_interface scf_phase_probe_mpi)
retire_fortran_modules("mcdhf;mcdhf_mpi;wfn-estimator;gj;gj_mpi;hyperfine;hyperfine_mpi"
    configure_debug_output_interface)
retire_fortran_modules("isotope;isotope_mpi;radial-density;radial-density_mpi" configure_debug_output_interface)
retire_fortran_modules("jj2lsj_conversion" jj2lsj_profile)
retire_fortran_modules("transition_mpi" calculate_biorthogonal_overlap_interface)
