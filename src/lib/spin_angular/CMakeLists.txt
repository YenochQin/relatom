# These units share the same interface and objects in all applications.
add_library(spin_angular_shared OBJECT
    angular_recoupling_backup.f90
    high_j_subshell_term_data.f90
    subshell_term_multiplicities.f90
    jj_reduced_coefficients.f90
    jj_reduced_coefficients_9.f90
    jj_reduced_coefficients_11.f90
    jj_tensor_coupling_tables.f90
    racah_coefficients_scott_fischer.f90
    packed_integer_digit.f90
    jj_subshell_term_decoding.f90
    angular_triangle_and_parity.f90
    quasispin_cg_rank_half.f90
    jj_reduced_cfp_two_electron_terms.f90
    jj_reduced_cfp_j_nine_halves.f90
    jj_reduced_w_j_one_half.f90
    jj_reduced_w_j_three_halves.f90
    jj_reduced_w_j_five_halves.f90
    jj_w_7_2_high_k.f90
    jj_reduced_w_j_seven_halves.f90
    jj_reduced_cfp.f90
    jj_reduced_w.f90
    jj_a_matrix_element_few_electrons.f90
    subshell_tensor_diagnostics.f90
    jj_intermediate_terms_same_parity.f90
    jj_intermediate_terms_ket_parity.f90
    jj_intermediate_terms_bra_parity.f90
    wigner_6j_triangle_selection.f90
    shared_tensor_rank_range.f90
    quasispin_projection_selection.f90
    subshell_permutation_sign.f90
    wigner_6j_with_j_one.f90
    wigner_6j_with_j_two.f90
    wigner_6j_with_j_three.f90
    wigner_6j_with_j_three_halves.f90
    racah_coefficients.f90
    wigner_6j_with_j_four.f90
    wigner_6j_with_j_one_half.f90
    wigner_6j.f90
    jj_aw_matrix_element.f90
    jj_w_matrix_element_high_j.f90
    jj_wa_matrix_element_high_j.f90
    quasispin_cg_rank_one_zero_projection.f90
    quasispin_cg_rank_one_unit_projection.f90
    quasispin_cg_zero_projection.f90
    jj_w_matrix_element.f90
    jj_ww_scalar_matrix_element.f90
    jj_wa_matrix_element.f90
    jj_aw_matrix_element_high_j.f90
    coulomb_angular_factor.f90
    wigner_9j_with_zero.f90
    wigner_9j.f90
    first_active_shell_recoupling.f90
    later_active_shell_recoupling.f90
    spectator_shell_chain_recoupling.f90
    pair_tensor_recoupling.f90
    final_shell_recoupling.f90
    three_subshell_ordering.f90
    two_subshell_recoupling.f90
    three_subshell_recoupling.f90
    four_subshell_recoupling.f90
    scalar_interaction_recoupling_selection.f90
    permuted_three_subshell_recoupling.f90
    jj_subshell_term_lookup.f90
    jj_subshell_state_packing.f90
    jj_active_subshell_states.f90
    breit_radial_rank_ranges.f90
    subshell_product_wa_a.f90
    subshell_product_w_w.f90
    subshell_product_a_a.f90
    subshell_product_a_aw.f90
    subshell_product_a_a_w.f90
    subshell_product_a_a_a_a.f90
    one_electron_same_subshell_recoupling.f90
    one_electron_two_subshell_recoupling.f90
    one_electron_tensor_recoupling_selection.f90
    one_electron_tensor_same_subshell.f90
    one_electron_tensor_between_subshells.f90
    one_electron_tensor_coefficients.f90
    one_electron_scalar_recoupling_selection.f90
    one_electron_scalar_same_subshell.f90
    one_electron_scalar_between_subshells.f90
    one_electron_scalar_coefficients.f90
)
set_target_properties(spin_angular_shared PROPERTIES Fortran_MODULE_DIRECTORY
    "${Fortran_MODULE_DIRECTORY_root}/spin_angular_shared")
target_link_libraries_Fortran(spin_angular_shared PRIVATE relatom_base angular_primitives)

# Both libraries compile identical shell algebra against their own concrete
# term collector. Only the full entry point exposes the legacy CI callback.
set(pair_sources
    fixed_occupations.f90
    two_electron_pair_transfer.f90
    single_transfer_triple_on_first_shell.f90
    single_transfer_triple_on_second_shell.f90
    spectator_transfer.f90
    single_transfer.f90
    three_shell_pair_split_or_join.f90
    two_electron_three_shell_transfer.f90
    four_shell_transfer_12_34.f90
    four_shell_transfer_13_24.f90
    four_shell_transfer_14_23.f90
    two_electron_four_shell_transfer.f90
    two_electron_shells.f90
)
add_library(spin_angular STATIC two_electron_output.f90 two_electron_interactions.f90
    selected_pair.f90 two_electron_angular_coefficients.f90
    ${pair_sources} $<TARGET_OBJECTS:spin_angular_shared>)
set_property(TARGET spin_angular PROPERTY ANGULAR_PAIR_SOURCES "${pair_sources}")
setup_fortran_modules(spin_angular)
target_include_directories(spin_angular PUBLIC $<TARGET_PROPERTY:spin_angular_shared,Fortran_MODULE_DIRECTORY>)
target_link_libraries_Fortran(spin_angular PRIVATE relatom_base core breit_angular_support)
install(TARGETS spin_angular DESTINATION lib/)
install(DIRECTORY "${Fortran_MODULE_DIRECTORY_root}/spin_angular_shared/" DESTINATION lib/spin_angular
    FILES_MATCHING PATTERN "*.mod")
retire_fortran_modules("spin_angular"
    jj_reduced_w_from_cfp
)
