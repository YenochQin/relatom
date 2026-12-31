set(common_sources
    common/write_lande_g_factors.f90
    ../hyperfine/common/read_hyperfine_options.f90
    ../hyperfine/common/read_mixing_blocks.f90
    ../hyperfine/common/hyperfine_one_electron_element.f90
    ../hyperfine/common/hyperfine_radial_integral.f90
)

if(GRASP_BUILD_SERIAL_APPS)
    add_executable(gj
        serial/compute_gj_only.f90
        serial/gj_run.f90
        serial/gj.f90
        ${common_sources}
    )
    target_link_libraries_Fortran(gj PUBLIC spin_angular breit_angular_support core relatom_base)
    install(TARGETS gj DESTINATION bin/)
endif()

if(TARGET mpi_module)
    add_executable(gj_mpi
        mpi/compute_gj_only_mpi.f90
        mpi/gj_mpi_run.f90
        mpi/gj_mpi.f90
        ${common_sources}
    )
    target_link_libraries_Fortran(gj_mpi PUBLIC mpi_module spin_angular breit_angular_support core relatom_base)
    install(TARGETS gj_mpi DESTINATION bin/)
endif()
