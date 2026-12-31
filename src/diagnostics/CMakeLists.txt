# Compile ordinary source files into independent module directories. The
# binding list names only the operations which differ from the application.
function(add_observed primary)
    if(NOT TARGET ${primary})
        return()
    endif()
    cmake_parse_arguments(PARSE_ARGV 1 spec "" "" "SOURCES;LIBRARIES")
    get_target_property(directory ${primary} SOURCE_DIR)
    get_target_property(original ${primary} SOURCES)
    get_target_property(kind ${primary} TYPE)
    set(files)
    foreach(item IN LISTS original)
        if(item STREQUAL "$<TARGET_OBJECTS:rci_breit_collector>")
            list(APPEND files "$<TARGET_OBJECTS:rci_breit_collector_observed>")
        elseif(item MATCHES "^\\$<")
            list(APPEND files "${item}")
        else()
            get_filename_component(path "${item}" ABSOLUTE BASE_DIR "${directory}")
            list(APPEND files "${path}")
        endif()
    endforeach()
    foreach(implementation IN LISTS spec_SOURCES)
        list(REMOVE_ITEM files "${PROJECT_SOURCE_DIR}/src/${implementation}")
        list(APPEND files "${CMAKE_CURRENT_SOURCE_DIR}/${implementation}")
    endforeach()
    if(kind STREQUAL "EXECUTABLE")
        set(target "${primary}_diag")
        add_executable(${target} ${files})
        set_target_properties(${target} PROPERTIES
            RUNTIME_OUTPUT_DIRECTORY "${CMAKE_RUNTIME_OUTPUT_DIRECTORY}/diagnostics")
    else()
        set(target "${primary}_observed")
        if(kind STREQUAL "OBJECT_LIBRARY")
            add_library(${target} OBJECT ${files})
        else()
            add_library(${target} STATIC ${files})
        endif()
    endif()
    set_target_properties(${target} PROPERTIES Fortran_MODULE_DIRECTORY
        "${Fortran_MODULE_DIRECTORY_root}/observed/${target}")
    target_link_libraries_Fortran(${target} PRIVATE ${spec_LIBRARIES})
endfunction()

# Use the same settings for platform-specific and fixed artwork sources.
set_source_files_properties("../lib/core/program_banners.f90" PROPERTIES COMPILE_OPTIONS
    "$<$<Fortran_COMPILER_ID:GNU>:-ffree-line-length-none>")
if(TARGET mpi_module)
    set_source_files_properties("../lib/mpi/mpi_runtime.f90" PROPERTIES Fortran_PREPROCESS ON)
    if(GRASP_OPENMPI_OSC_SM)
        set_property(SOURCE "../lib/mpi/mpi_runtime.f90" APPEND PROPERTY COMPILE_DEFINITIONS GRASP_OPENMPI_OSC_SM)
    endif()
endif()


add_observed(core
    SOURCES
        lib/relatom_base/debug_output_settings.f90
        lib/core/angular_block_io.f90
        lib/core/angular_coefficient_buffer.f90
        lib/core/angular_window_storage.f90
        lib/core/binary_stream_channel.f90
        lib/core/binary_stream_writer.f90
        lib/core/config_options.f90
        lib/core/coulomb_terms.f90
        lib/core/csf_occupation_storage.f90
        lib/core/debug_selection.f90
        lib/core/machine_constants.f90
        lib/core/mcp_coefficient_output.f90
        lib/core/memory_budget.f90
        lib/core/memory_comparison.f90
        lib/core/memory_ledger.f90
        lib/core/memory_settings.f90
        lib/core/memory_snapshot.f90
        lib/core/orbital_samples.f90
        lib/core/property_debug_output.f90
        lib/core/radial_ascii_plot.f90
        lib/core/radial_input_operations.f90
        lib/core/radial_node_count.f90
        lib/core/radial_operations.f90
        lib/core/radial_orbital_orthogonalization.f90
        lib/core/solver_memory.f90
        lib/core/solver_profile.f90
    LIBRARIES relatom_base relatom_version)
target_include_directories(core_observed PUBLIC $<TARGET_PROPERTY:angular_primitives,Fortran_MODULE_DIRECTORY>)
target_link_libraries(core_observed PUBLIC csf_descriptor)

add_observed(breit_angular_support
    SOURCES
        lib/breit_angular_support/breit_angular_coefficient_buffer.f90
        lib/breit_angular_support/collect_breit_angular_coefficient.f90
    LIBRARIES relatom_base core_observed)

add_observed(spin_angular
    SOURCES
        lib/spin_angular/selected_pair.f90
        lib/spin_angular/two_electron_output.f90
    LIBRARIES relatom_base core_observed breit_angular_support_observed)
target_include_directories(spin_angular_observed PUBLIC $<TARGET_PROPERTY:spin_angular_shared,Fortran_MODULE_DIRECTORY>)

add_observed(davidson_eigensolver
    SOURCES
        lib/davidson_eigensolver/davidson_callbacks.f90
        lib/davidson_eigensolver/davidson_iteration.f90
    LIBRARIES core_observed relatom_base)

add_observed(mpi_module
    SOURCES
        lib/mpi/mpi_davidson_checks.f90
        lib/mpi/mpi_davidson_transport.f90
        lib/mpi/mpi_grant_layout.f90
        lib/mpi/mpi_memory_budget.f90
        lib/mpi/mpi_origin_partners.f90
        lib/mpi/mpi_shared_csf_descriptors.f90
        lib/mpi/mpi_solver_memory.f90
    LIBRARIES relatom_base core_observed davidson_eigensolver_observed)
if(TARGET mpi_module_observed)
    target_link_libraries(mpi_module_observed PUBLIC MPI::MPI_Fortran)
endif()

get_target_property(angular_common_sources rangular_support ANGULAR_SHARED_SOURCES)
add_subdirectory("../apps/spin-angular/diagnostics" "spin-angular")

if(NOT RELATOM_BUILD_DIAGNOSTICS AND NOT BUILD_TESTING)
    return()
endif()

add_observed(wfn-estimator
    SOURCES
        apps/wfn-estimator/build_thomas_fermi_potential.f90
        apps/wfn-estimator/wfn_estimator_main.f90
    LIBRARIES spin_angular_observed core_observed relatom_base)

add_observed(hyperfine
    SOURCES
        apps/hyperfine/serial/hyperfine_main.f90
    LIBRARIES spin_angular_observed breit_angular_support_observed core_observed relatom_base)

add_observed(hyperfine_mpi
    SOURCES
        apps/hyperfine/mpi/hyperfine_mpi_main.f90
    LIBRARIES mpi_module_observed spin_angular_observed breit_angular_support_observed core_observed relatom_base)

add_observed(gj
    SOURCES
        apps/gj/serial/gj.f90
    LIBRARIES spin_angular_observed breit_angular_support_observed core_observed relatom_base)

add_observed(gj_mpi
    SOURCES
        apps/gj/mpi/gj_mpi.f90
    LIBRARIES mpi_module_observed spin_angular_observed breit_angular_support_observed core_observed relatom_base)

add_observed(radial-density
    SOURCES
        apps/radial-density/common/radial_density_main.f90
    LIBRARIES spin_angular_observed breit_angular_support_observed core_observed relatom_base)

add_observed(radial-density_mpi
    SOURCES
        apps/radial-density/common/radial_density_main.f90
    LIBRARIES mpi_module_observed spin_angular_observed breit_angular_support_observed core_observed relatom_base)

add_observed(isotope
    SOURCES
        apps/isotope/common/isotope_fixed_groups.f90
        apps/isotope/common/isotope_sms_terms.f90
        apps/isotope/serial/isotope_main.f90
        apps/isotope/serial/isotope_sequence.f90
    LIBRARIES spin_angular_observed breit_angular_support_observed core_observed relatom_base)

add_observed(isotope_mpi
    SOURCES
        apps/isotope/common/isotope_fixed_groups.f90
        apps/isotope/common/isotope_sms_terms.f90
        apps/isotope/mpi/isotope_direct_rows.f90
        apps/isotope/mpi/isotope_group_collectives.f90
        apps/isotope/mpi/isotope_mpi_main.f90
        apps/isotope/mpi/isotope_representatives.f90
        apps/isotope/mpi/isotope_sequence.f90
        apps/isotope/mpi/isotope_sms_selection.f90
    LIBRARIES mpi_module_observed spin_angular_observed breit_angular_support_observed core_observed relatom_base)

add_observed(rci_breit_collector
    SOURCES
        apps/ci-solver/common/collect_breit_angular_coefficient.f90
    LIBRARIES breit_angular_support_observed core_observed relatom_base)

add_observed(rci_common
    SOURCES
        apps/ci-solver/common/ci_mixing_output.f90
        apps/ci-solver/common/ci_profile.f90
        apps/ci-solver/common/rci_disk_product.f90
    LIBRARIES spin_angular_observed breit_angular_support_observed core_observed relatom_base)

add_observed(ci-solver
    SOURCES
        apps/ci-solver/serial/assemble_ci_matrix.f90
        apps/ci-solver/serial/diagonalize_hamiltonian_block.f90
    LIBRARIES rci_common_observed davidson_eigensolver_observed spin_angular_observed breit_angular_support_observed core_observed relatom_base)

add_observed(ci-solver_mpi
    SOURCES
        apps/ci-solver/mpi/assemble_ci_matrix.f90
        apps/ci-solver/mpi/diagonalize_hamiltonian_block.f90
    LIBRARIES rci_common_observed mpi_module_observed davidson_eigensolver_observed spin_angular_observed breit_angular_support_observed core_observed relatom_base)

add_observed(transition_common
    SOURCES
        apps/transition/common/build_transition_bessel_functions.f90
        apps/transition/common/transition_group_output.f90
        apps/transition/common/transition_traces.f90
    LIBRARIES spin_angular_observed core_observed relatom_base)

add_observed(transition_serial
    SOURCES
        apps/transition/serial/transition_serial_orbitals.f90
        apps/transition/serial/calculate_biorthogonal_overlap.f90
    LIBRARIES transition_common_observed spin_angular_observed breit_angular_support_observed core_observed relatom_base)

add_observed(transition
    SOURCES
        apps/transition/serial/rtransition_main.f90
    LIBRARIES transition_serial_observed transition_common_observed davidson_eigensolver_observed spin_angular_observed breit_angular_support_observed core_observed relatom_base)

add_observed(transition_phase
    SOURCES
        apps/transition/serial/rtransition_phase_main.f90
    LIBRARIES transition_serial_observed transition_common_observed davidson_eigensolver_observed spin_angular_observed breit_angular_support_observed core_observed relatom_base)

add_observed(transition_mpi
    SOURCES
        apps/transition/mpi/transition_mpi_coordination.f90
    LIBRARIES transition_common_observed davidson_eigensolver_observed mpi_module_observed spin_angular_observed breit_angular_support_observed core_observed relatom_base)

add_observed(biorthogonal_common
    SOURCES
        apps/biorthtransform/common/biorthogonal_budget.f90
        apps/biorthtransform/common/biorthogonal_occupations.f90
        apps/biorthtransform/common/biorthogonal_profile.f90
        apps/biorthtransform/common/biorthogonal_transfers.f90
        apps/biorthtransform/common/calculate_orbital_overlap_matrix.f90
        apps/biorthtransform/common/calculate_subshell_overlap.f90
        apps/biorthtransform/common/orbital_rotation.f90
        apps/biorthtransform/common/sort_biorthogonal_mcp.f90
        apps/biorthtransform/common/transfer_cursor.f90
        apps/biorthtransform/common/transfer_storage.f90
        apps/biorthtransform/common/write_matrix.f90
    LIBRARIES spin_angular_observed core_observed relatom_base)

add_observed(biorthtransform
    SOURCES
        apps/biorthtransform/serial/biorthogonal_rotation.f90
        apps/biorthtransform/serial/transfer_driver.f90
        apps/biorthtransform/serial/transform_ci_coefficients.f90
    LIBRARIES biorthogonal_common_observed spin_angular_observed breit_angular_support_observed core_observed relatom_base)

add_observed(biorthtransform_mpi
    SOURCES
        apps/biorthtransform/mpi/biorthogonal_budget_mpi.f90
        apps/biorthtransform/mpi/biorthogonal_rotation.f90
        apps/biorthtransform/mpi/transfer_driver.f90
        apps/biorthtransform/mpi/transform_ci_coefficients.f90
    LIBRARIES biorthogonal_common_observed mpi_module_observed spin_angular_observed breit_angular_support_observed core_observed relatom_base)

add_observed(jj2lsj_conversion
    SOURCES
        apps/jj2lsj/jj2lsj_driver.f90
        apps/jj2lsj/jj2lsj_f_index.f90
        apps/jj2lsj/jj2lsj_input.f90
        apps/jj2lsj/jj2lsj_profile.f90
        apps/jj2lsj/jj2lsj_unique_labels.f90
    LIBRARIES core_observed spin_angular_observed relatom_base)

if(TARGET jj2lsj_conversion_observed)
    target_sources(jj2lsj_conversion_observed INTERFACE $<TARGET_OBJECTS:jj2lsj_thread_kernels>)
    if(GRASP_JJ2LSJ_OPENMP)
        set_property(TARGET jj2lsj_conversion_observed PROPERTY JJ2LSJ_OPENMP TRUE)
        target_link_libraries(jj2lsj_conversion_observed PUBLIC OpenMP::OpenMP_Fortran)
    endif()
endif()

add_observed(jj2lsj_omp
    SOURCES
        apps/jj2lsj/jj2lsj_main.f90
    LIBRARIES jj2lsj_conversion_observed spin_angular_observed core_observed relatom_base)

add_observed(rmcdhf_common
    SOURCES
        apps/mcdhf/common/angular_contractions.f90
        apps/mcdhf/common/angular_group_operations.f90
        apps/mcdhf/common/angular_potential_replay.f90
        apps/mcdhf/common/angular_verification.f90
        apps/mcdhf/common/angular_window_operations.f90
        apps/mcdhf/common/apply_lagrange_constraints.f90
        apps/mcdhf/common/contraction_budget.f90
        apps/mcdhf/common/damp_orbital_update.f90
        apps/mcdhf/common/integrate_radial_inward.f90
        apps/mcdhf/common/list_direct_potential.f90
        apps/mcdhf/common/list_exchange_potential.f90
        apps/mcdhf/common/mcdhf_solver_memory.f90
        apps/mcdhf/common/orthogonalize_same_kappa_orbitals.f90
        apps/mcdhf/common/potential_channels.f90
        apps/mcdhf/common/potential_group_index.f90
        apps/mcdhf/common/potential_index_profile.f90
        apps/mcdhf/common/print_radial_wavefunction.f90
        apps/mcdhf/common/radial_equation_defects.f90
        apps/mcdhf/common/radial_trial_control.f90
        apps/mcdhf/common/scf_cycle_detection.f90
        apps/mcdhf/common/scf_damping_control.f90
        apps/mcdhf/common/scf_detail.f90
        apps/mcdhf/common/scf_diagnostics.f90
        apps/mcdhf/common/scf_eigen_storage.f90
        apps/mcdhf/common/scf_eta_decomposition.f90
        apps/mcdhf/common/scf_issue_output.f90
        apps/mcdhf/common/scf_level_output.f90
        apps/mcdhf/common/scf_phase_analysis.f90
        apps/mcdhf/common/scf_radial_assessment.f90
        apps/mcdhf/common/scf_snapshot.f90
        apps/mcdhf/common/serial_angular_profile.f90
        apps/mcdhf/common/solve_radial_eigenvalue.f90
        apps/mcdhf/common/solve_radial_orbital.f90
        apps/mcdhf/common/sparse_density.f90
    LIBRARIES core_observed relatom_base)

add_observed(mcdhf
    SOURCES
        apps/mcdhf/serial/assemble_hamiltonian_block.f90
        apps/mcdhf/serial/assemble_orbital_potential_coefficients.f90
        apps/mcdhf/serial/build_direct_radial_potential.f90
        apps/mcdhf/serial/build_exchange_radial_potential.f90
        apps/mcdhf/serial/build_orbital_potential.f90
        apps/mcdhf/serial/calculate_lagrange_multipliers.f90
        apps/mcdhf/serial/configure_debug_output.f90
        apps/mcdhf/serial/diagonalize_hamiltonian_block.f90
        apps/mcdhf/serial/improve_orbital.f90
        apps/mcdhf/serial/rmcdhf_main.f90
        apps/mcdhf/serial/run_scf_iterations.f90
        apps/mcdhf/serial/solve_hamiltonian_blocks.f90
        apps/mcdhf/serial/update_scf_mixing.f90
    LIBRARIES rmcdhf_common_observed davidson_eigensolver_observed core_observed relatom_base)

add_observed(mcdhf_mpi
    SOURCES
        apps/mcdhf/mpi/assemble_hamiltonian_block.f90
        apps/mcdhf/mpi/assemble_orbital_potential_coefficients.f90
        apps/mcdhf/mpi/build_direct_radial_potential.f90
        apps/mcdhf/mpi/build_exchange_radial_potential.f90
        apps/mcdhf/mpi/build_orbital_potential_mpi.f90
        apps/mcdhf/mpi/calculate_lagrange_multipliers_mpi.f90
        apps/mcdhf/mpi/configure_debug_output.f90
        apps/mcdhf/mpi/configure_debug_output_mpi.f90
        apps/mcdhf/mpi/diagonalize_hamiltonian_block_mpi.f90
        apps/mcdhf/mpi/improve_orbital_mpi.f90
        apps/mcdhf/mpi/mcp_density_contractions.f90
        apps/mcdhf/mpi/rmcdhf_mcp_io.f90
        apps/mcdhf/mpi/rmcdhf_mpi_main.f90
        apps/mcdhf/mpi/run_scf_iterations_mpi.f90
        apps/mcdhf/mpi/scf_phase_probe_mpi.f90
        apps/mcdhf/mpi/solve_hamiltonian_blocks_mpi.f90
        apps/mcdhf/mpi/update_scf_mixing_mpi.f90
    LIBRARIES rmcdhf_common_observed mpi_module_observed davidson_eigensolver_observed core_observed relatom_base)
