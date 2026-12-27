add_library(biorthogonal_common STATIC
    biorthogonal_transition_selection.f90
    biorthogonal_subshell_layout.f90
    biorthogonal_angular_cache.f90
    biorthogonal_final_wavefunction_input.f90
    biorthogonal_initial_wavefunction_input.f90
    biorthogonal_orbital_order.f90
    biorthogonal_orbital_rotations.f90
    biorthogonal_profile.f90
    biorthogonal_occupations.f90
    biorthogonal_budget.f90
    biorthogonal_staging.f90
    biorthogonal_transfers.f90
    biorthogonal_subshell_mapping.f90
    build_subshell_transformation_matrix.f90
    combine_upper_lower_factors.f90
    combine_vectors.f90
    copy_state_csf_data.f90
    factor_lower_upper.f90
    final_state_radial_integral.f90
    find_integer_extremum.f90
    initial_state_radial_integral.f90
    interpolate_final_orbital.f90
    interpolate_initial_orbital.f90
    invert_banded_matrix.f90
    invert_dense_submatrix.f90
    mcp_coefficient_storage.f90
    multiply_submatrices.f90
    print_matrix_symmetry.f90
    sort_biorthogonal_mcp.f90
    write_matrix.f90
    write_transformed_radial_wavefunctions.f90
)
setup_fortran_modules(biorthogonal_common)
target_link_libraries_Fortran(biorthogonal_common PRIVATE spin_angular core relatom_base)
install(TARGETS biorthogonal_common DESTINATION lib/)
retire_fortran_modules("biorthogonal_common"
    copy_vector_interface fill_vector_interface scale_vector_interface
    sum_integer_vector_interface transpose_matrix_interface vector_inner_product_interface
)
