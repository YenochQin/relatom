if(GRASP_BUILD_SERIAL_APPS)
    add_executable(wavefunction-quality
        quality_report_format.f90
        radial_grid_identification.f90
        radial_snapshot_inspection.f90
        mixing_snapshot_inspection.f90
        inspect_report_tables.f90
        wavefunction_quality_command.f90
        wavefunction_quality_main.f90
    )
    setup_fortran_modules(wavefunction-quality)
    target_link_libraries_Fortran(wavefunction-quality PUBLIC core relatom_base)
    install(TARGETS wavefunction-quality DESTINATION bin/)
endif()
