# Algebra used by the shared angular objects. Building the producer must
# not pull in the complete solver runtime just to obtain these modules.
add_library(angular_primitives OBJECT
    angular_momentum_triangle.f90
    csf_pair_quantum_numbers.f90
    csf_quantum_queries.f90
    log_factorial_cache.f90
    one_electron_csf_filter.f90
    reduced_angular_matrix_element.f90
    relativistic_three_j.f90
    subshell_occupation_class.f90
)
set_target_properties(angular_primitives PROPERTIES Fortran_MODULE_DIRECTORY
    "${Fortran_MODULE_DIRECTORY_root}/angular_primitives")
target_link_libraries_Fortran(angular_primitives PRIVATE relatom_base)
# Exclude stale private copies from the compiler search path on upgrades.
# Installation still publishes these module interfaces with each archive.
get_target_property(primitive_sources angular_primitives SOURCES)
foreach(source IN LISTS primitive_sources)
    get_filename_component(stem "${source}" NAME_WE)
    file(REMOVE "${Fortran_MODULE_DIRECTORY_root}/core/${stem}.mod"
        "${Fortran_MODULE_DIRECTORY_root}/angular_runtime/${stem}.mod")
endforeach()

add_library(core STATIC
    $<TARGET_OBJECTS:angular_primitives>
    angular_buffer_storage.f90
    angular_term_storage.f90
    angular_dataset_files.f90
    angular_window_format.f90
    binary_stream_io.f90
    binary_stream_channel.f90
    binary_stream_output.f90
    machine_limits.f90
    memory_resources.f90
    memory_policy_rules.f90
    memory_arithmetic.f90
    potential_coefficient_storage.f90
    radial_potential.f90
    radial_equation_coefficients.f90
    radial_difference_coefficients.f90
    radial_status.f90
    radial_derivative_stencil.f90
    radial_stepping_coefficients.f90
    radial_quadrature_weights.f90
    radial_node_count_settings.f90
    memory_budget.f90
    memory_snapshot.f90
    memory_settings.f90
    biorthogonal_state_files.f90
    state_file_services.f90
    ci_cache_io.f90
    angular_sparse_storage.f90
    angular_index.f90
    angular_preload.f90
    angular_window_storage.f90
    angular_block_io.f90
    angular_reader.f90
    angular_solver_input.f90
    calculation_state_files.f90
    config_file.f90
    config_options.f90
    application_config.f90
    radial_config.f90
    csf_descriptor_c_bindings.f90
    csf_occupation_storage.f90
    rmcdhf_csf_input.f90
    csf_full_basis_reader.f90
    csf_basis_merging.f90
    rci_csf_block_reader.f90
    csf_descriptor_reader.f90
    posix_services.f90
    stream_files.c
    binary_stream_codec.f90
    binary_stream_publish.f90
    binary_stream_writer.f90
    angular_coefficient_buffer.f90
    nonnegative_atan2.f90
    complex_gamma.f90
    integer_format.f90
    integer_format_with_context.f90
    half_integer_format.f90
    coulomb_terms.f90
    closed_shell_mcp.f90
    radial_extrema.f90
    radial_node_count.f90
    dirac_coulomb_radial_orbital.f90
    sparse_dot_and_scatter.f90
    radial_wavefunction_derivatives.f90
    alternating_exponential_series.f90
    lande_factors.f90
    fermi_nucleus.f90
    log_factorial_table.f90
    decimal_digit_check.f90
    subshell_label_selection.f90
    two_electron_csf_filter.f90
    sparse_eigensolver_initial_basis.f90
    aitken_interpolation.f90
    radial_quadrature.f90
    weighted_radial_overlap.f90
    vinti_radial_integral.f90
    orbital_samples.f90
    radial_orbital_interpolation.f90
    level_selection_parser.f90
    nucleus_data_format.f90
    orbital_projection_steps.f90
    radial_orbital_orthogonalization.f90
    angular_cache_encoding.f90
    mixing_file_format.f90
    radial_wavefunction_format.f90
    radial_orbital_mapping.f90
    radial_header_table.f90
    radial_subspace_analysis.f90
    radial_orbital_projection.f90
    radial_input_operations.f90
    radial_wavefunction_records.f90
    solver_dimensions.f90
    solver_allocations.f90
    solver_memory.f90
    block_level_selection.f90
    nuclear_coulomb_potential.f90
    file_positioning.f90
    radial_grid_factors.f90
    radial_grid_setup.f90
    property_radial_grid.f90
    property_report.f90
    one_electron_radial_integral.f90
    radial_operations.f90
    csf_basis_loader.f90
    nucleus_data_input.f90
    machine_constants.f90
    radial_dirac_coefficients.f90
    radial_stencil_weights.f90
    radial_wavefunction_input.f90
    hartree_yz_functions.f90
    slater_radial_integral.f90
    sparse_symmetric_matvec.f90
    radial_origin_blocks.f90
    radial_origin_solution.f90
    program_banners.f90
    terminal_output.f90
    run_timer.f90
    run_report.f90
    csf_progress.f90
)
# Keep the complete UTF-8 artwork rows together, including rows over 132 bytes.
set_source_files_properties(program_banners.f90 PROPERTIES COMPILE_OPTIONS "$<$<Fortran_COMPILER_ID:GNU>:-ffree-line-length-none>")
setup_fortran_modules(core)
target_include_directories(core PUBLIC $<TARGET_PROPERTY:angular_primitives,Fortran_MODULE_DIRECTORY>)
install(DIRECTORY "${Fortran_MODULE_DIRECTORY_root}/angular_primitives/" DESTINATION lib/core
    FILES_MATCHING PATTERN "*.mod")
target_link_libraries(core PUBLIC csf_descriptor)
target_link_libraries_Fortran(core PRIVATE relatom_base relatom_version)
install(TARGETS core DESTINATION lib/)
retire_fortran_modules("core"
    memory_comparison memory_ledger solver_profile property_debug_output mcp_coefficient_output
    serial_mcp_header calendar_clock file_open integer_vector_copy real_vector_initialization
    angular_recoupling_tables coulomb_tensor_rank_range csf_byte_packing subshell_parent_table
)
