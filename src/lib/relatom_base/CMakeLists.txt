add_library(relatom_base STATIC
    csf_basis_blocks.f90
    input_error_handling.f90
    cal_constants.f90
    grasp_parameters.f90
    blas_lapack_interfaces.f90
    biorthogonal_orbital_sets.f90
    angular_coefficient_buffer_state.f90
    numeric_constants.f90
    angular_screening.f90
    calculation_file_units.f90
    mathematical_constants.f90
    physical_constants.f90
    atomic_unit_conversions.f90
    relativistic_parameters.f90
    coulomb_parameters.f90
    atomic_calculation_state.f90
    calculation_input_defaults.f90
    eigenstate_expansions.f90
    first_order_csf_cutoffs.f90
    radial_grid_state.f90
    hamiltonian_symmetry_blocks.f90
    sparse_hamiltonian_storage.f90
    angular_symmetry_labels.f90
    csf_pair_angular_state.f90
    nuclear_model_parameters_state.f90
    isotope_properties.f90
    nuclear_potential_state.f90
    orbital_csf_basis.f90
    selected_level_indices.f90
    csf_coupling_data.f90
    level_symmetry_metadata.f90
    radial_quadrature_workspace.f90
    radial_wavefunctions.f90
)
setup_fortran_modules(relatom_base)
target_link_libraries(relatom_base PUBLIC LAPACK::LAPACK)
install(TARGETS relatom_base DESTINATION lib/)
retire_fortran_modules("relatom_base" debug_output_settings)
retire_fortran_modules("grasp_shared"
    array_memory_management angular_coupling_triads angular_coupling_workspace angular_matrix_element_workspace array_storage_size
    calculation_header csf_match_workspace csf_pair_subshell_couplings final_orbital_rotation_matrix
    initial_orbital_rotation_matrix legacy_plant_settings orbital_overlap_control standard_io_units subshell_term_table
)
