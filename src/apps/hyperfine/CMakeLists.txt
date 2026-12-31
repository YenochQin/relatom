set(common_sources
    common/read_hyperfine_options.f90
    common/read_mixing_blocks.f90
    common/hyperfine_one_electron_element.f90
    common/hyperfine_radial_integral.f90
    common/hyperfine_nuclear_factors.f90
    common/open_summary_file.f90
    common/write_input_summary.f90
)

if(GRASP_BUILD_SERIAL_APPS)
    add_executable(hyperfine
        serial/calculate_hyperfine_matrix_elements.f90
        serial/hyperfine_run.f90
        serial/hyperfine_main.f90
        ${common_sources}
    )
    target_link_libraries_Fortran(hyperfine PUBLIC spin_angular breit_angular_support core relatom_base)
    install(TARGETS hyperfine DESTINATION bin/)
endif()

if(TARGET mpi_module)
    add_executable(hyperfine_mpi
        mpi/calculate_hyperfine_matrix_elements_mpi.f90
        mpi/hyperfine_mpi_run.f90
        mpi/hyperfine_mpi_main.f90
        ${common_sources}
    )
    target_link_libraries_Fortran(hyperfine_mpi PUBLIC mpi_module spin_angular breit_angular_support core relatom_base)
    install(TARGETS hyperfine_mpi DESTINATION bin/)
endif()
