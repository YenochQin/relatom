# Compile the common sources with the density_parallel module supplied by each target.
set(common_sources
    common/read_mixing_blocks.f90
    common/read_radial_density_input.f90
    common/configure_debug_output.f90
    common/natural_orbitals.f90
    common/density_calculation.f90
    common/radial_density_main.f90
)

if(GRASP_BUILD_SERIAL_APPS)
    add_executable(radial-density
        serial/density_parallel_serial.f90
        ${common_sources}
    )
    setup_fortran_modules(radial-density)
    target_link_libraries_Fortran(radial-density PUBLIC spin_angular core relatom_base)
    install(TARGETS radial-density DESTINATION bin/)
endif()

if(TARGET mpi_module)
    add_executable(radial-density_mpi
        mpi/density_parallel_mpi.f90
        ${common_sources}
    )
    setup_fortran_modules(radial-density_mpi)
    target_link_libraries_Fortran(radial-density_mpi PUBLIC mpi_module spin_angular core relatom_base)
    install(TARGETS radial-density_mpi DESTINATION bin/)
endif()
