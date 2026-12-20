add_executable(biorthtransform_mpi
    open_biorthogonal_angular_cache.f90
    calculate_orbital_overlap_matrix.f90
    select_biorthogonal_symmetries.f90
    read_state_mixing_coefficients.f90
    calculate_subshell_overlap.f90
    prepare_biorthogonal_subshells.f90
    read_biorthogonal_mcp.f90
    write_biorthogonal_mcp.f90
    configure_radial_grid.f90
    apply_subshell_transfer.f90
    transform_ci_coefficients.f90
    transform_orbital_sets.f90
    biorthtransform_mpi_main.f90
)
target_link_libraries_Fortran(biorthtransform_mpi PUBLIC biorthogonal_common spin_angular breit_angular_support mpi_module core grasp_shared)
install(TARGETS biorthtransform_mpi DESTINATION bin/)
