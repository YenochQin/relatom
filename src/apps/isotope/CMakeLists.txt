add_executable(isotope-line-shift isotope_line_shift_main.f90)
target_link_libraries_Fortran(isotope-line-shift PRIVATE core relatom_base)
install(TARGETS isotope-line-shift DESTINATION bin/)

set(common_sources
    common/isotope_shift_options.f90
    common/isotope_mass_shift_report.f90
    common/isotope_group_storage.f90
    common/isotope_sms_terms.f90
    common/isotope_radial_factors.f90
    common/isotope_matrix_elements.f90
    common/isotope_fixed_groups.f90
    common/field_shift_contraction.f90
    common/sms_contraction.f90
    common/open_isotope_shift_angular_cache.f90
    common/read_field_shift_factors.f90
    common/read_seltzer_field_shift_factors.f90
    common/calculate_field_shift_factors.f90
    common/calculate_seltzer_field_shift_factors.f90
    common/fit_electron_density.f90
    common/read_mixing_blocks.f90
    common/prepare_isotope_calculation.f90
    common/interpolate_electron_density.f90
    common/field_shift_radial_integral.f90
    common/field_shift_radial_integral_vector.f90
    common/normal_mass_shift_radial_integral.f90
    common/specific_mass_shift_radial_integral_2.f90
    common/specific_mass_shift_radial_integral_3.f90
    common/open_summary_file.f90
    common/read_specific_mass_shift.f90
    common/calculate_specific_mass_shift.f90
    common/first_spin_angular_factor.f90
    common/second_spin_angular_factor.f90
)

if(GRASP_BUILD_SERIAL_APPS)
    add_executable(isotope
        serial/isotope_run.f90
        serial/isotope_main.f90
        serial/isotope_sequence.f90
        serial/calculate_isotope_shifts.f90
        ${common_sources}
    )
    target_link_libraries_Fortran(isotope PUBLIC relatom_base core spin_angular breit_angular_support relatom_base core)
    install(TARGETS isotope DESTINATION bin/)
endif()

if(TARGET mpi_module)
    add_executable(isotope_mpi
        mpi/isotope_gather.f90
        mpi/isotope_sms_selection.f90
        mpi/isotope_mpi_contractions.f90
        mpi/isotope_group_collectives.f90
        mpi/isotope_direct_blocks.f90
        mpi/isotope_pair_filter.f90
        mpi/isotope_representatives.f90
        mpi/isotope_row_storage.f90
        mpi/isotope_group_index.f90
        mpi/isotope_direct_rows.f90
        mpi/read_field_shift_factors_mpi.f90
        mpi/read_seltzer_field_shift_factors_mpi.f90
        mpi/calculate_field_shift_factors_mpi.f90
        mpi/calculate_seltzer_field_shift_factors_mpi.f90
        mpi/isotope_sequence.f90
        mpi/calculate_isotope_shifts_mpi.f90
        mpi/read_specific_mass_shift_mpi.f90
        mpi/calculate_specific_mass_shift_mpi.f90
        mpi/isotope_mpi_run.f90
        mpi/isotope_mpi_main.f90
        ${common_sources}
    )
    target_link_libraries_Fortran(isotope_mpi PUBLIC mpi_module relatom_base core spin_angular breit_angular_support relatom_base core)
    install(TARGETS isotope_mpi DESTINATION bin/)
endif()
