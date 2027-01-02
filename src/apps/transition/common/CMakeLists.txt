add_library(transition_common STATIC
    transition_basis_blocks.f90
    transition_coordination.f90
    transition_bessel_workspace.f90
    transition_matrix_workspace.f90
    transition_radial_factors.f90
    transition_multipoles.f90
    radiative_line_strengths.f90
    transition_angular_generation.f90
    transition_csf_contraction.f90
    transition_strengths.f90
    transition_level_pairs.f90
    transition_line_report.f90
    transition_bessel_table.f90
    build_transition_bessel_functions.f90
    map_merged_orbitals.f90
    read_transition_mixing_coefficients.f90
    resize_transition_integral_arrays.f90
    single_particle_transition_element.f90
    transition_pair_staging.f90
    transition_group_records.f90
    transition_group_output.f90
    sort_transition_angular_coefficients.f90
    transition_angular_cache.f90
    transition_final_wavefunction_input.f90
    transition_initial_wavefunction_input.f90
    transition_output_cutoff.f90
)
target_link_libraries_Fortran(transition_common PRIVATE spin_angular core relatom_base)

# Register archives, module directories and retirement in one install script.
# Installing the parent directory also executes its child's install script.
set(transition_refresh_script "${CMAKE_CURRENT_BINARY_DIR}/RefreshTransitionInstall.cmake")
configure_file("${PROJECT_SOURCE_DIR}/cmake/RefreshTransitionInstall.cmake" "${transition_refresh_script}" COPYONLY)
function(install_transition_libraries)
    foreach(library IN LISTS ARGV)
        install(CODE "set(transition_archive \"$<TARGET_FILE:${library}>\")
            set(transition_modules \"${Fortran_MODULE_DIRECTORY_root}/${library}\")
            include(\"${transition_refresh_script}\")")
    endforeach()
    install(TARGETS ${ARGV} DESTINATION lib/)
    foreach(library IN LISTS ARGV)
        setup_fortran_modules(${library})
    endforeach()
    retire_transition_modules()
endfunction()

if(GRASP_BUILD_SERIAL_APPS)
    add_subdirectory("../serial" "${PROJECT_BINARY_DIR}/src/apps/transition/serial")
else()
    # A serial install also replaces the matching archive in an older prefix.
    string(CONFIGURE [[
        set(serial_archive "$ENV{DESTDIR}${CMAKE_INSTALL_PREFIX}/lib/@CMAKE_STATIC_LIBRARY_PREFIX@transition_serial@CMAKE_STATIC_LIBRARY_SUFFIX@")
        if(EXISTS "${serial_archive}")
            execute_process(COMMAND "@CMAKE_AR@" t "${serial_archive}" OUTPUT_VARIABLE members
                COMMAND_ERROR_IS_FATAL ANY)
            string(CONCAT retired_member "(load_(initial|final)_lsj_labels|write_lsj_transition_probability|"
                "write_transition_level_energies|open_transition_angular_cache|"
                "(read|write)_transition_angular_coefficients|write_transition_csf_weights)\\.f90\\.o")
            if(members MATCHES "${retired_member}")
                message(FATAL_ERROR "Upgrade this prefix with GRASP_BUILD_SERIAL_APPS=ON to replace both transition archives.")
            endif()
        endif()
    ]] check_serial_archive @ONLY)
    install(CODE "${check_serial_archive}")
    install_transition_libraries(transition_common)
endif()
