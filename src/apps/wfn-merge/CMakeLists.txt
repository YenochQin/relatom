add_executable(wfn-merge
    ../wavefunction-quality/quality_report_format.f90
    wfn_merge_command.f90
    orbital_merge_report.f90
    wfn_merge_main.f90
)
setup_fortran_modules(wfn-merge)
target_link_libraries_Fortran(wfn-merge PUBLIC core relatom_base)
install(TARGETS wfn-merge DESTINATION bin/)
