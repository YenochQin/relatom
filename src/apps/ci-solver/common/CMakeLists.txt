# RCI's filtered collector must precede the default collector from breit_angular_support.
add_library(rci_breit_collector OBJECT collect_breit_angular_coefficient.f90)
target_link_libraries_Fortran(rci_breit_collector PRIVATE breit_angular_support relatom_base)

set(RELATOM_BREIT_POWER_BYTES "131072" CACHE STRING "Breit power and reciprocal cache bytes per rank (0 disables storage)")
# CMake numeric comparisons lose precision at the int64 boundary.
string(LENGTH "${RELATOM_BREIT_POWER_BYTES}" power_digits)
if(NOT RELATOM_BREIT_POWER_BYTES MATCHES "^(0|[1-9][0-9]*)$" OR power_digits GREATER 19 OR
   (power_digits EQUAL 19 AND RELATOM_BREIT_POWER_BYTES STRGREATER "9223372036854775807"))
    message(FATAL_ERROR "RELATOM_BREIT_POWER_BYTES must be a nonnegative decimal int64 without leading zeros")
endif()
set(RELATOM_BREIT_BESSEL_BYTES "0" CACHE STRING "Experimental Breit kernel envelope bytes per rank (0 disables)")
# CMake numeric comparisons lose precision at the int64 boundary.
string(LENGTH "${RELATOM_BREIT_BESSEL_BYTES}" bessel_digits)
if(NOT RELATOM_BREIT_BESSEL_BYTES MATCHES "^(0|[1-9][0-9]*)$" OR bessel_digits GREATER 19 OR
   (bessel_digits EQUAL 19 AND RELATOM_BREIT_BESSEL_BYTES STRGREATER "9223372036854775807"))
    message(FATAL_ERROR "RELATOM_BREIT_BESSEL_BYTES must be a nonnegative decimal int64 without leading zeros")
endif()
configure_file(breit_power_config.f90.in breit_power_config.f90 @ONLY)

add_library(rci_common STATIC
    "${CMAKE_CURRENT_BINARY_DIR}/breit_power_config.f90"
    breit_radial_powers.f90
    breit_kernel_cache.f90
    rci_csf_cutoffs.f90
    hamiltonian_correction_flags.f90
    ci_config.f90
    ci_hamiltonian_rows.f90
    ci_shared.f90
    ci_radial_cache.f90
    breit_bessel_workspace.f90
    breit_frequency_scale.f90
    accumulate_closed_shell_breit.f90
    breit_bessel_cache_keys.f90
    breit_core_occupations.f90
    breit_integral_tables.f90
    breit_table_layout.f90
    breit_radial_integral.f90
    breit_radial_integral_1.f90
    breit_radial_integral_2.f90
    breit_radial_integral_3.f90
    breit_radial_integral_4.f90
    breit_radial_integral_5.f90
    breit_radial_integral_6.f90
    breit_rank_offsets.f90
    build_breit_bessel_kernels.f90
    build_fourth_order_vacuum_polarization.f90
    build_nuclear_charge_distribution.f90
    qed_scaling.f90
    build_qed_self_energy.f90
    build_second_order_vacuum_polarization.f90
    build_vacuum_polarization.f90
    calculate_vacuum_polarization_integral.f90
    calculate_vinti_integral.f90
    ci_restart_units.f90
    ci_assembly_counts.f90
    ci_row_output.f90
    ci_report.f90
    radial_integral_cache.f90
    coulomb_integral_table.f90
    coulomb_radial_integral.f90
    coulomb_rank_offsets.f90
    distributed_slater_integrals.f90
    evaluate_breit_hartree_z.f90
    fullerton_rinker_k_function.f90
    fullerton_rinker_l_function.f90
    hydrogenic_radial_components.f90
    hydrogenic_self_energy_factor.f90
    kinetic_energy_integral.f90
    klarsfeld_maquet_self_energy_factor.f90
    kinetic_energy_integral_table.f90
    lookup_breit_radial_integral.f90
    lookup_slater_integral.f90
    mohr_self_energy_factor.f90
    nuclear_charge_distribution.f90
    one_electron_integral.f90
    prepare_correction_integral_tables.f90
    qed_orbital_cutoffs.f90
    radial_density_ratio.f90
    rci_level_energies.f90
    rci_matrix_reuse.f90
    ci_storage_plan.f90
    ci_disk_rows.f90
    ci_mixing_output.f90
    rci_disk_product.f90
    rci_matrix_file_position.f90
    rci_prerun_settings.f90
    rci_restart_records.f90
    read_ci_level_selection.f90
    reduce_sparse_matrix_product.f90
    satisfies_breit_group1_triangle.f90
    satisfies_breit_group2_triangle.f90
    satisfies_coulomb_triangle.f90
    scf_previous_eigenvectors.f90
    self_energy_integral_tabulation.f90
    tabulate_breit_integrals_1.f90
    tabulate_breit_integrals_2.f90
    tabulate_slater_integrals.f90
    transverse_radial_integral.f90
    vacuum_polarization_integral.f90
    vacuum_polarization_integral_table.f90
    vinti_integral_table.f90
    $<TARGET_OBJECTS:rci_breit_collector>
)
setup_fortran_modules(rci_common)
target_link_libraries_Fortran(rci_common PRIVATE spin_angular breit_angular_support core relatom_base)
install(TARGETS rci_common DESTINATION lib/)
retire_fortran_modules("rci_common" find_breit_integral_index_interface hydrogenic_radial_overlap_interface rci_hamiltonian_records)
