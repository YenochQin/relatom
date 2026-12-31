add_executable(spin-angular
    angular_pair_cache.f90
    rangular_reuse.f90
    rangular_input.f90
    read_calculation_options.f90
    write_mcp_sparsity_summary.f90
    angular_serial_block.f90
    compute_mcp_angular_coefficients.f90
    open_mcp_outputs.f90
    angular_serial_run.f90
    rangular_main.f90
)
target_link_libraries_Fortran(spin-angular PUBLIC rangular_support angular_runtime relatom_base)
install(TARGETS spin-angular DESTINATION bin/)
setup_fortran_modules(spin-angular)
retire_fortran_modules("spin-angular" configure_debug_output_interface)
