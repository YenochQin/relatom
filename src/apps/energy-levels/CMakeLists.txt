add_executable(energy-levels energy_input.f90 energy_levels_main.f90 file_identity.c)
target_link_libraries_Fortran(energy-levels PRIVATE core relatom_base)
install(TARGETS energy-levels DESTINATION bin/ COMPONENT energy-levels)
