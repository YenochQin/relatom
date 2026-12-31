add_executable(wfn-estimator
    hydrogenic_screening.f90
    initial_orbital_selection.f90
    initial_orbital_source.f90
    wfn_estimator_input.f90
    integrate_radial_tail.f90
    integrate_homogeneous_radial_segment.f90
    solve_homogeneous_radial_equation.f90
    estimate_hydrogenic_orbitals.f90
    estimate_from_saved_orbitals.f90
    estimate_thomas_fermi_orbitals.f90
    thomas_fermi_screening.f90
    build_thomas_fermi_potential.f90
    print_uninitialized_orbitals.f90
    set_hydrogenic_screening.f90
    open_summary_file.f90
    write_input_summary.f90
    write_initial_wavefunction_summary.f90
    write_initial_radial_wavefunctions.f90
    generate_initial_radial_wavefunctions.f90
    read_calculation_options.f90
    wfn_estimator_run.f90
    wfn_estimator_main.f90
)
target_link_libraries_Fortran(wfn-estimator PUBLIC spin_angular core relatom_base)
install(TARGETS wfn-estimator DESTINATION bin/)

# Keep the header parser and discard the unused Parquet code in the Rust archive.
include(CheckLinkerFlag)
if(APPLE)
    set(rwfnestimate_dead_strip "LINKER:-dead_strip")
else()
    set(rwfnestimate_dead_strip "LINKER:--gc-sections")
endif()
check_linker_flag(Fortran "${rwfnestimate_dead_strip}" GRASP_RWFNESTIMATE_DEAD_STRIP)
if(GRASP_RWFNESTIMATE_DEAD_STRIP)
    target_link_options(wfn-estimator PRIVATE "${rwfnestimate_dead_strip}")
endif()
