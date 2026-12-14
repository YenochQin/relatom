add_executable(energy-levels energy_levels_main.f90 file_identity.c)
target_link_libraries_Fortran(energy-levels PRIVATE core grasp_shared)
install(TARGETS energy-levels DESTINATION bin/ COMPONENT energy-levels)
