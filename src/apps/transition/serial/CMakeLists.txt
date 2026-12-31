add_library(transition_serial STATIC
    transition_serial_driver.f90
    transition_serial_orbitals.f90
    load_final_transition_basis.f90
    load_initial_transition_basis.f90
    merge_transition_basis_records.f90
    merge_transition_csf_bases.f90
    read_multipole_options.f90
    read_transition_options.f90
)
target_link_libraries_Fortran(transition_serial PUBLIC transition_common spin_angular breit_angular_support core relatom_base)
install_transition_libraries(transition_serial transition_common)
retire_fortran_modules("transition_serial"
    calculate_biorthogonal_overlap_interface
    read_final_radial_wavefunctions_interface read_initial_radial_wavefunctions_interface sort_transition_angular_coefficients_interface
)

add_executable(transition rtransition_main.f90)
add_executable(transition_phase rtransition_phase_main.f90)
foreach(driver IN ITEMS transition transition_phase)
    target_link_libraries_Fortran(${driver} PRIVATE transition_serial transition_common
        davidson_eigensolver spin_angular breit_angular_support core relatom_base)
endforeach()
install(TARGETS transition transition_phase DESTINATION bin/)
