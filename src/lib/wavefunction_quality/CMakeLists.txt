add_library(wavefunction_quality STATIC
    radial_equation_defects.f90
    quality_report_format.f90
    radial_grid_identification.f90
    radial_snapshot_inspection.f90
    mixing_snapshot_inspection.f90
)
setup_fortran_modules(wavefunction_quality)
target_link_libraries_Fortran(wavefunction_quality PUBLIC core grasp_shared)
install(TARGETS wavefunction_quality DESTINATION lib/)
