add_executable(transition_mpi
    calculate_biorthogonal_overlap.f90
    read_multipole_options.f90
    read_transition_options.f90
    load_initial_transition_basis.f90
    load_final_transition_basis.f90
    merge_transition_basis_records.f90
    merge_transition_csf_bases.f90
    transition_mpi_coordination.f90
    rtransition_mpi_main.f90
)
target_link_libraries_Fortran(transition_mpi PUBLIC transition_common davidson_eigensolver spin_angular breit_angular_support mpi_module core relatom_base)
install(TARGETS transition_mpi DESTINATION bin/)
