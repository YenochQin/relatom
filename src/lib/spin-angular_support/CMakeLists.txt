add_library(rangular_support STATIC
    angular_coefficient_channels.f90
    angular_record_trace.f90
    angular_scratch.f90
    lbl_angular_reuse.f90
    mcp_generation_options.f90
    rangular_input_summary.f90
    rangular_profile.f90
)
setup_fortran_modules(rangular_support)
target_link_libraries_Fortran(rangular_support PRIVATE core grasp_shared)
install(TARGETS rangular_support DESTINATION lib/)
retire_fortran_modules("rangular_support" locate_mcp_restart_position_interface rangular_summary_file)
