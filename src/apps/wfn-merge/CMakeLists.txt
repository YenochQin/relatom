add_executable(wfn-merge
    ../wavefunction-quality/quality_report_format.f90
    ../wavefunction-quality/radial_grid_identification.f90
    wfn_merge_command.f90
    orbital_merge_validation.f90
    projection_tables.f90
    ../hyperfine/common/hyperfine_radial_integral.f90
    orbital_readback.f90
    orbital_handoff.f90
    orbital_merge_report.f90
    wfn_merge_main.f90
)
setup_fortran_modules(wfn-merge)
target_link_libraries_Fortran(wfn-merge PUBLIC core relatom_base)
install(TARGETS wfn-merge DESTINATION bin/)
