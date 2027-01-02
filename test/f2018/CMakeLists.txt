# Diagnostic switches below and the standalone compiler probes use gfortran.
function(gnu_test_compile_options target)
    if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
        target_compile_options(${target} ${ARGN})
    endif()
endfunction()

add_executable(test.f2018_scf_state_lifecycle scf_state_lifecycle.f90)
target_link_libraries_Fortran(test.f2018_scf_state_lifecycle PRIVATE rmcdhf_common_observed core_observed relatom_base)
add_test(NAME f2018_scf_state_lifecycle COMMAND test.f2018_scf_state_lifecycle)
add_executable(test.f2018_scf_multiplier_pairs scf_multiplier_pairs.f90)
target_link_libraries_Fortran(test.f2018_scf_multiplier_pairs PRIVATE rmcdhf_common_observed core_observed relatom_base)
gnu_test_compile_options(test.f2018_scf_multiplier_pairs PRIVATE -fcheck=all -fbacktrace)
add_test(NAME f2018_scf_multiplier_pairs COMMAND test.f2018_scf_multiplier_pairs)
add_test(NAME f2018_scf_duplicate_pair_order COMMAND test.f2018_scf_multiplier_pairs duplicate)
set_tests_properties(f2018_scf_duplicate_pair_order PROPERTIES WILL_FAIL TRUE)
add_executable(test.f2018_correlation_phase correlation_phase.f90)
target_link_libraries_Fortran(test.f2018_correlation_phase PRIVATE rmcdhf_common_observed core_observed relatom_base)
add_test(NAME f2018_correlation_phase COMMAND test.f2018_correlation_phase)
add_executable(test.f2018_scf_phase scf_phase.f90)
target_link_libraries_Fortran(test.f2018_scf_phase PRIVATE rmcdhf_common_observed core_observed relatom_base)
add_test(NAME f2018_scf_phase COMMAND test.f2018_scf_phase)
set_tests_properties(f2018_scf_phase PROPERTIES PASS_REGULAR_EXPRESSION "min_rcond= +1[.]0+E[+]000 log_gain= +0[.]0+E[+]000")
add_executable(test.f2018_scf_decisions scf_decisions.f90)
target_link_libraries_Fortran(test.f2018_scf_decisions PRIVATE rmcdhf_common_observed core_observed relatom_base)
add_test(NAME f2018_scf_decisions COMMAND test.f2018_scf_decisions)
add_executable(test.f2018_eta_decomposition eta_decomposition.f90)
target_link_libraries_Fortran(test.f2018_eta_decomposition PRIVATE rmcdhf_common_observed core_observed relatom_base)
gnu_test_compile_options(test.f2018_eta_decomposition PRIVATE -fcheck=all -fbacktrace)
add_test(NAME f2018_eta_decomposition COMMAND test.f2018_eta_decomposition)
add_executable(test.f2018_radial_boundaries radial_boundaries.f90)
target_link_libraries_Fortran(test.f2018_radial_boundaries PRIVATE rmcdhf_common_observed core_observed relatom_base)
gnu_test_compile_options(test.f2018_radial_boundaries PRIVATE -fcheck=all -fbacktrace)
add_test(NAME f2018_radial_boundaries COMMAND test.f2018_radial_boundaries)
add_executable(test.f2018_radial_defects radial_defects.f90)
target_link_libraries_Fortran(test.f2018_radial_defects PRIVATE rmcdhf_common_observed core_observed relatom_base)
add_test(NAME f2018_radial_defects COMMAND test.f2018_radial_defects)
if(TARGET mpi_module AND MPIEXEC_EXECUTABLE)
    add_executable(test.f2018_scf_radial_mpi scf_radial_mpi.f90)
    target_link_libraries_Fortran(test.f2018_scf_radial_mpi PRIVATE rmcdhf_common_observed mpi_module_observed core_observed relatom_base)
    add_test(NAME f2018_scf_radial_mpi COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2
        ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test.f2018_scf_radial_mpi> ${MPIEXEC_POSTFLAGS})
    set_tests_properties(f2018_scf_radial_mpi PROPERTIES TIMEOUT 30 PROCESSORS 2)
endif()

if(Python3_Interpreter_FOUND AND TARGET wfn-estimator)
    set(scf_stopping_check "${CMAKE_CURRENT_SOURCE_DIR}/check_scf_stopping.py")
    if(TARGET mcdhf AND TARGET spin-angular)
        add_test(NAME f2018_scf_stopping_serial COMMAND "${Python3_EXECUTABLE}"
            "${scf_stopping_check}" $<TARGET_FILE_DIR:mcdhf>)
        set_tests_properties(f2018_scf_stopping_serial PROPERTIES TIMEOUT 120)
    endif()
    if(TARGET mcdhf_mpi AND TARGET spin-angular_mpi AND MPIEXEC_EXECUTABLE)
        add_test(NAME f2018_scf_stopping_mpi COMMAND "${Python3_EXECUTABLE}"
            "${scf_stopping_check}" $<TARGET_FILE_DIR:mcdhf_mpi>
            "${MPIEXEC_EXECUTABLE}" ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS})
        set_tests_properties(f2018_scf_stopping_mpi PROPERTIES TIMEOUT 180 PROCESSORS 2)
    endif()
endif()

function(add_radial_factor_test name fixture)
    add_executable(test.${name} ${fixture})
    set_fortran_module_path(test.${name})
    target_link_libraries_Fortran(test.${name} PRIVATE core relatom_base)
    if(TARGET rci_common AND TARGET rmcdhf_common)
        target_compile_definitions(test.${name} PRIVATE CHECK_OWNERS)
        target_link_libraries_Fortran(test.${name} PRIVATE rci_common rmcdhf_common core relatom_base)
    endif()
    if(CMAKE_SYSTEM_NAME STREQUAL "Linux" AND CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
        target_sources(test.${name} PRIVATE radial_allocation_failure.c)
        target_compile_definitions(test.${name} PRIVATE WRAP_MALLOC)
        target_link_options(test.${name} PRIVATE "LINKER:--wrap=malloc")
    endif()
endfunction()
add_radial_factor_test(f2018_radial_factors radial_factor_lifecycle.F90)
add_test(NAME f2018_radial_factors COMMAND test.f2018_radial_factors)
if(TARGET mpi_module)
    add_radial_factor_test(f2018_radial_factors_mpi radial_factor_lifecycle.F90)
    target_compile_definitions(test.f2018_radial_factors_mpi PRIVATE CHECK_MPI)
    target_link_libraries_Fortran(test.f2018_radial_factors_mpi PRIVATE mpi_module)
    add_test(NAME f2018_radial_factors_mpi COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2
        ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test.f2018_radial_factors_mpi> ${MPIEXEC_POSTFLAGS})
    set_tests_properties(f2018_radial_factors_mpi PROPERTIES TIMEOUT 45 PROCESSORS 2)
endif()

add_radial_factor_test(f2018_scf_factor_cache scf_factor_cache.F90)
add_test(NAME f2018_scf_factor_cache COMMAND test.f2018_scf_factor_cache)
if(TARGET mpi_module)
    add_radial_factor_test(f2018_scf_factor_cache_mpi scf_factor_cache.F90)
    target_compile_definitions(test.f2018_scf_factor_cache_mpi PRIVATE CHECK_MPI)
    target_link_libraries_Fortran(test.f2018_scf_factor_cache_mpi PRIVATE mpi_module)
    add_test(NAME f2018_scf_factor_cache_mpi COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2
        ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test.f2018_scf_factor_cache_mpi> ${MPIEXEC_POSTFLAGS})
    set_tests_properties(f2018_scf_factor_cache_mpi PROPERTIES TIMEOUT 45 PROCESSORS 2)
endif()

add_radial_factor_test(f2018_breit_kernel_cache breit_kernel_cache_test.F90)
add_test(NAME f2018_breit_kernel_cache COMMAND test.f2018_breit_kernel_cache)
if(TARGET mpi_module)
    add_radial_factor_test(f2018_breit_kernel_cache_mpi breit_kernel_cache_test.F90)
    target_compile_definitions(test.f2018_breit_kernel_cache_mpi PRIVATE CHECK_MPI)
    target_link_libraries_Fortran(test.f2018_breit_kernel_cache_mpi PRIVATE mpi_module)
    add_test(NAME f2018_breit_kernel_cache_mpi COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2
        ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test.f2018_breit_kernel_cache_mpi> ${MPIEXEC_POSTFLAGS})
    set_tests_properties(f2018_breit_kernel_cache_mpi PROPERTIES TIMEOUT 45 PROCESSORS 2)
endif()

foreach(bad_order negative high type2 type6)
    add_test(NAME f2018_breit_order_${bad_order} COMMAND test.f2018_breit_kernel_cache ${bad_order})
    set_tests_properties(f2018_breit_order_${bad_order} PROPERTIES WILL_FAIL TRUE)
endforeach()

add_executable(test.f2018_relativity_state relativity_state.f90)
target_link_libraries_Fortran(test.f2018_relativity_state PRIVATE relatom_base)
add_test(NAME f2018_relativity_state COMMAND test.f2018_relativity_state)

add_executable(test.f2018_library_modules library_modules.f90)
target_link_libraries_Fortran(test.f2018_library_modules PRIVATE core relatom_base)
add_test(NAME f2018_library_modules COMMAND test.f2018_library_modules)

add_executable(test.f2018_strict_warning_boundaries strict_warning_boundaries.f90)
target_link_libraries_Fortran(test.f2018_strict_warning_boundaries PRIVATE csf_text_oracle rmcdhf_common jj2lsj_conversion core relatom_base)
add_test(NAME f2018_strict_warning_boundaries COMMAND test.f2018_strict_warning_boundaries)

add_executable(test.f2018_breit_procedure_hooks breit_procedure_hooks.f90)
target_link_libraries_Fortran(test.f2018_breit_procedure_hooks PRIVATE breit_angular_support_observed core_observed relatom_base)
add_test(NAME f2018_breit_procedure_hooks COMMAND test.f2018_breit_procedure_hooks)

add_executable(test.f2018_ci-solver_breit_cutoff rci_breit_cutoff.f90 $<TARGET_OBJECTS:rci_breit_collector>)
target_link_libraries_Fortran(test.f2018_ci-solver_breit_cutoff PRIVATE breit_angular_support core relatom_base)
add_test(NAME f2018_ci-solver_breit_cutoff COMMAND test.f2018_ci-solver_breit_cutoff)
if(Python3_Interpreter_FOUND)
    add_executable(test.f2018_nucleus_data_input nucleus_data_probe.f90)
    target_link_libraries_Fortran(test.f2018_nucleus_data_input PRIVATE core relatom_base)
    add_test(NAME f2018_nucleus_data_input COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_nucleus_data_input.py ${PROJECT_SOURCE_DIR}/data/nucleus.nml
        serial $<TARGET_FILE:test.f2018_nucleus_data_input> $<TARGET_FILE:nucleus>)
    set_tests_properties(f2018_nucleus_data_input PROPERTIES TIMEOUT 30)
    if(TARGET mpi_module AND MPIEXEC_EXECUTABLE)
        add_executable(test.f2018_nucleus_data_input_mpi nucleus_data_mpi_probe.f90)
        target_link_libraries_Fortran(test.f2018_nucleus_data_input_mpi PRIVATE mpi_module core relatom_base)
        add_test(NAME f2018_nucleus_data_input_mpi COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/check_nucleus_data_input.py ${PROJECT_SOURCE_DIR}/data/nucleus.nml
            mpi ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
            $<TARGET_FILE:test.f2018_nucleus_data_input_mpi> ${MPIEXEC_POSTFLAGS})
        set_tests_properties(f2018_nucleus_data_input_mpi PROPERTIES TIMEOUT 45 PROCESSORS 2)
    endif()

    add_executable(test.f2018_breit_radial breit_radial_contracts.F90)
    target_link_libraries_Fortran(test.f2018_breit_radial PRIVATE breit_angular_support core relatom_base)
    add_test(NAME f2018_breit_radial COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_breit_radial.py $<TARGET_FILE:test.f2018_breit_radial>)
    if(TARGET mpi_module)
        add_executable(test.f2018_breit_radial_mpi breit_radial_contracts.F90)
        target_compile_definitions(test.f2018_breit_radial_mpi PRIVATE CHECK_MPI)
        target_link_libraries_Fortran(test.f2018_breit_radial_mpi PRIVATE breit_angular_support core relatom_base mpi_module)
        add_test(NAME f2018_breit_radial_mpi COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/check_breit_radial.py ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2
            ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test.f2018_breit_radial_mpi> ${MPIEXEC_POSTFLAGS})
        set_tests_properties(f2018_breit_radial_mpi PROPERTIES TIMEOUT 40 PROCESSORS 2)
    endif()
    set_tests_properties(f2018_breit_radial PROPERTIES TIMEOUT 40)
endif()

add_executable(test.f2018_davidson davidson_contracts.F90)
set_fortran_module_path(test.f2018_davidson)
add_executable(test.f2018_davidson_observed davidson_contracts.F90)
set_fortran_module_path(test.f2018_davidson_observed)
target_link_libraries_Fortran(test.f2018_davidson_observed PRIVATE davidson_eigensolver_observed core_observed relatom_base)
target_link_libraries_Fortran(test.f2018_davidson PRIVATE davidson_eigensolver core relatom_base)
add_executable(test.f2018_davidson_lifecycle davidson_lifecycle.F90)
set_fortran_module_path(test.f2018_davidson_lifecycle)
target_link_libraries_Fortran(test.f2018_davidson_lifecycle PRIVATE davidson_eigensolver core relatom_base)
add_test(NAME f2018_davidson_lifecycle COMMAND test.f2018_davidson_lifecycle)
if(TARGET mpi_module)
    add_executable(test.f2018_davidson_lifecycle_mpi davidson_lifecycle.F90)
    set_fortran_module_path(test.f2018_davidson_lifecycle_mpi)
    target_compile_definitions(test.f2018_davidson_lifecycle_mpi PRIVATE CHECK_MPI)
    target_link_libraries_Fortran(test.f2018_davidson_lifecycle_mpi PRIVATE mpi_module davidson_eigensolver core relatom_base)
    add_test(NAME f2018_davidson_lifecycle_mpi COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2
        ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test.f2018_davidson_lifecycle_mpi> ${MPIEXEC_POSTFLAGS})
    set_tests_properties(f2018_davidson_lifecycle_mpi PROPERTIES TIMEOUT 60 PROCESSORS 2
        ENVIRONMENT "RELATOM_DAVIDSON_CHECKS=0")
endif()
add_test(NAME f2018_davidson_contracts COMMAND test.f2018_davidson)
add_test(NAME f2018_davidson_early COMMAND test.f2018_davidson early)
add_test(NAME f2018_davidson_cluster COMMAND test.f2018_davidson cluster)
add_test(NAME f2018_davidson_limit COMMAND test.f2018_davidson_observed limit)
add_test(NAME f2018_davidson_limit_identity COMMAND "${Python3_EXECUTABLE}"
    "${CMAKE_CURRENT_SOURCE_DIR}/check_davidson_limit.py"
    $<TARGET_FILE:test.f2018_davidson> $<TARGET_FILE:test.f2018_davidson_observed>)
add_test(NAME f2018_davidson_neighbor COMMAND test.f2018_davidson neighbor)
set_tests_properties(f2018_davidson_limit PROPERTIES TIMEOUT 30 PASS_REGULAR_EXPRESSION
    "Davidson initial iter=1 subspace=3 root=1 residual= +2[.]50.*root=2 residual= +5[.]00.*Davidson final iter=2.*root=2.*PASS Davidson iteration limit")
set_tests_properties(f2018_davidson_contracts f2018_davidson_early f2018_davidson_cluster PROPERTIES TIMEOUT 30)
if(TARGET ci-solver)
    add_executable(test.f2018_shared_physics shared_physics.f90)
    target_link_libraries_Fortran(test.f2018_shared_physics PRIVATE rci_common core relatom_base)
    add_test(NAME f2018_shared_physics COMMAND test.f2018_shared_physics)

    add_executable(test.f2018_ci-solver_matrix_summary rci_matrix_summary.f90
        "${PROJECT_SOURCE_DIR}/src/apps/ci-solver/serial/assemble_ci_matrix_from_restart.f90")
    set_property(TARGET test.f2018_ci-solver_matrix_summary PROPERTY Fortran_MODULE_DIRECTORY
        "${Fortran_MODULE_DIRECTORY_root}/test.f2018_ci-solver_matrix_summary")
    target_link_libraries_Fortran(test.f2018_ci-solver_matrix_summary PRIVATE rci_common rmcdhf_common core relatom_base)
    add_test(NAME f2018_ci-solver_matrix_summary COMMAND test.f2018_ci-solver_matrix_summary)
endif()
# Use the production block loader and eigensolver with small storage thresholds.
foreach(variant ci-solver ci-solver_mpi)
    if(NOT TARGET ${variant})
        continue()
    endif()
    get_target_property(app ${variant} SOURCE_DIR)
    set(target test.f2018_storage_${variant})
    set(initial_target test.f2018_initial_${variant})
    add_executable(${initial_target} ci_initial_failure.F90
        "${app}/initialize_dense_eigenvectors.f90" "${app}/initialize_sparse_eigenvectors.f90")
    set_fortran_module_path(${initial_target})
    target_link_libraries_Fortran(${initial_target} PRIVATE rci_common core relatom_base)
    if(variant STREQUAL "ci-solver_mpi")
        target_sources(${initial_target} PRIVATE "${app}/ci_restart_rows.f90")
        target_compile_definitions(${initial_target} PRIVATE CHECK_MPI)
        target_link_libraries_Fortran(${initial_target} PRIVATE mpi_module)
        add_test(NAME f2018_ci_initial_mpi COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_ci_initial.py
            ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS} $<TARGET_FILE:${initial_target}> ${MPIEXEC_POSTFLAGS})
        set_tests_properties(f2018_ci_initial_mpi PROPERTIES TIMEOUT 180 PROCESSORS 2)
    else()
        add_test(NAME f2018_ci_initial_serial COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_ci_initial.py
            $<TARGET_FILE:${initial_target}>)
        set_tests_properties(f2018_ci_initial_serial PROPERTIES TIMEOUT 30)
    endif()
    add_executable(${target} rci_storage.F90
        "${app}/ci_block_solution.f90"
        "${app}/diagonalize_hamiltonian_block.f90"
        "${app}/initialize_dense_eigenvectors.f90" "${app}/initialize_sparse_eigenvectors.f90"
        "${app}/multiply_sparse_hamiltonian.f90" "${app}/multiply_restart_hamiltonian.f90")
    set_property(TARGET ${target} PROPERTY Fortran_MODULE_DIRECTORY "${Fortran_MODULE_DIRECTORY_root}/${target}")
    target_link_libraries_Fortran(${target} PRIVATE rci_common core davidson_eigensolver relatom_base)
    if(variant STREQUAL "ci-solver_mpi")
        target_sources(${target} PRIVATE "${app}/ci_restart_rows.f90")
        add_executable(test.f2018_davidson_replay_mpi EXCLUDE_FROM_ALL davidson_mpi_replay.f90)
        # The diagnostic inventory checks every object in compile_commands.json.
        if(GRASP_DIAGNOSTIC_BUILD)
            set_property(TARGET test.f2018_davidson_replay_mpi PROPERTY EXCLUDE_FROM_ALL FALSE)
        endif()
        target_link_libraries_Fortran(test.f2018_davidson_replay_mpi PRIVATE mpi_module_observed davidson_eigensolver_observed core_observed relatom_base)
        add_executable(test.f2018_davidson_driver_mpi davidson_mpi_driver.f90)
        target_link_libraries_Fortran(test.f2018_davidson_driver_mpi PRIVATE mpi_module_observed davidson_eigensolver_observed core_observed relatom_base)
        add_executable(test.f2018_davidson_policies_mpi davidson_policies.f90)
        target_link_libraries_Fortran(test.f2018_davidson_policies_mpi PRIVATE mpi_module davidson_eigensolver core relatom_base)
        add_test(NAME f2018_davidson_policies_mpi COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2
            ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test.f2018_davidson_policies_mpi> ${MPIEXEC_POSTFLAGS})
        set_tests_properties(f2018_davidson_policies_mpi PROPERTIES TIMEOUT 120 PROCESSORS 2
            ENVIRONMENT "RELATOM_DAVIDSON_CHECKS=0;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
        foreach(ranks 1 2 4)
            add_test(NAME f2018_davidson_driver_mpi_${ranks} COMMAND ${Python3_EXECUTABLE}
                ${CMAKE_CURRENT_SOURCE_DIR}/check_davidson_driver.py ${ranks}
                ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${ranks} ${MPIEXEC_PREFLAGS}
                $<TARGET_FILE:test.f2018_davidson_driver_mpi> ${MPIEXEC_POSTFLAGS})
            set_tests_properties(f2018_davidson_driver_mpi_${ranks} PROPERTIES TIMEOUT 100 PROCESSORS ${ranks})
        endforeach()
        add_executable(test.f2018_davidson_checks_mpi davidson_mpi_checks.f90 ci_davidson_checks.f90)
        set_property(TARGET test.f2018_davidson_checks_mpi PROPERTY Fortran_MODULE_DIRECTORY
            "${Fortran_MODULE_DIRECTORY_root}/test.f2018_davidson_checks_mpi")
        target_link_libraries_Fortran(test.f2018_davidson_checks_mpi PRIVATE mpi_module_observed davidson_eigensolver_observed core_observed relatom_base)
        add_test(NAME f2018_davidson_checks_mpi COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/check_davidson_mpi.py ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2
            ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test.f2018_davidson_checks_mpi> ${MPIEXEC_POSTFLAGS})
        set_tests_properties(f2018_davidson_checks_mpi PROPERTIES TIMEOUT 60 PROCESSORS 2)
        target_compile_definitions(${target} PRIVATE CHECK_MPI)
        target_link_libraries_Fortran(${target} PRIVATE mpi_module)
        add_test(NAME f2018_ci_boundary_mpi COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_ci_boundary.py
            ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS} $<TARGET_FILE:${target}> ${MPIEXEC_POSTFLAGS})
        set_tests_properties(f2018_ci_boundary_mpi PROPERTIES PROCESSORS 2)
        add_test(NAME f2018_ci_products_mpi COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 4
            ${MPIEXEC_PREFLAGS} $<TARGET_FILE:${target}> ${MPIEXEC_POSTFLAGS} products)
        set_tests_properties(f2018_ci_products_mpi PROPERTIES TIMEOUT 30 PROCESSORS 4)
        foreach(scenario span selection)
            add_test(NAME f2018_ci_${scenario}_mpi COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:${target}> ${MPIEXEC_POSTFLAGS} ${scenario})
            set_tests_properties(f2018_ci_${scenario}_mpi PROPERTIES TIMEOUT 30 PROCESSORS 2
                PASS_REGULAR_EXPRESSION "PASS CI root ${scenario}")
        endforeach()
        foreach(ranks 1 2 4)
            foreach(storage sparse dense disk)
                set(name f2018_ci-solver_${storage}_mpi_${ranks})
                add_test(NAME ${name} COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${ranks}
                    ${MPIEXEC_PREFLAGS} $<TARGET_FILE:${target}> ${MPIEXEC_POSTFLAGS} ${storage})
                set_tests_properties(${name} PROPERTIES TIMEOUT 30 PROCESSORS ${ranks}
                    ENVIRONMENT "RELATOM_DAVIDSON_CHECKS=1" PASS_REGULAR_EXPRESSION "PASS RCI storage")
            endforeach()
        endforeach()
    else()
        add_test(NAME f2018_ci_boundary_serial COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_ci_boundary.py
            $<TARGET_FILE:${target}>)
        add_test(NAME f2018_ci_products_serial COMMAND ${target} products)
        foreach(scenario span selection)
            add_test(NAME f2018_ci_${scenario}_serial COMMAND ${target} ${scenario})
            set_tests_properties(f2018_ci_${scenario}_serial PROPERTIES TIMEOUT 20
                PASS_REGULAR_EXPRESSION "PASS CI root ${scenario}")
        endforeach()
        foreach(storage sparse disk)
            add_test(NAME f2018_ci-solver_${storage}_serial COMMAND ${target} ${storage})
            set_tests_properties(f2018_ci-solver_${storage}_serial PROPERTIES TIMEOUT 20 PASS_REGULAR_EXPRESSION "PASS RCI storage")
        endforeach()
    endif()
endforeach()
foreach(variant serial mpi)
    if(TEST f2018_ci_boundary_${variant})
        set_tests_properties(f2018_ci_boundary_${variant} PROPERTIES TIMEOUT 120
            ENVIRONMENT "OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    endif()
endforeach()
add_executable(test.f2018_rk_count rk_count.F90 rk_count_doubles.f90)
set_property(TARGET test.f2018_rk_count PROPERTY Fortran_MODULE_DIRECTORY "${Fortran_MODULE_DIRECTORY_root}/test.f2018_rk_count")
target_link_libraries_Fortran(test.f2018_rk_count PRIVATE rci_common core relatom_base)
add_test(NAME f2018_rk_count COMMAND test.f2018_rk_count)
set_tests_properties(f2018_rk_count PROPERTIES TIMEOUT 30)
add_executable(test.f2018_nmtejj nmtejj_probe.f90)
add_executable(test.f2018_linear_algebra linear_algebra_contracts.f90)
target_link_libraries_Fortran(test.f2018_linear_algebra PRIVATE relatom_base)
add_test(NAME f2018_linear_algebra_contracts COMMAND test.f2018_linear_algebra)
add_executable(test.bndinv bndinv_precision.f90)
target_link_libraries_Fortran(test.bndinv PRIVATE biorthogonal_common)
add_test(NAME f2018_bndinv_precision COMMAND test.bndinv)
add_executable(test.biorthogonal_origin_exponents biorthogonal_origin_exponents.f90)
target_link_libraries_Fortran(test.biorthogonal_origin_exponents PRIVATE biorthogonal_common transition_common core relatom_base)
file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/biorthogonal_origin_exponents")
add_test(NAME f2018_biorthogonal_origin_exponents COMMAND test.biorthogonal_origin_exponents)
set_tests_properties(f2018_biorthogonal_origin_exponents PROPERTIES
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/biorthogonal_origin_exponents")
if(Python3_Interpreter_FOUND)
    add_executable(test.radial_orbital_interpolation radial_orbital_interpolation_contracts.f90)
    target_link_libraries_Fortran(test.radial_orbital_interpolation PRIVATE biorthogonal_common core relatom_base)
    add_test(NAME f2018_radial_orbital_interpolation COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_radial_orbital_interpolation.py $<TARGET_FILE:test.radial_orbital_interpolation>)
    set_tests_properties(f2018_radial_orbital_interpolation PROPERTIES TIMEOUT 30)
    if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
        add_test(NAME f2018_blas_lapack_config
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_blas_lapack_config.py
            "${CMAKE_COMMAND}" "${CMAKE_Fortran_COMPILER}" "${CMAKE_AR}")
        set_tests_properties(f2018_blas_lapack_config PROPERTIES TIMEOUT 120)
    endif()
    add_test(NAME f2018_library_source_style COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_fortran_source_style.py lib)
    add_test(NAME f2018_application_source_style COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_fortran_source_style.py apps)
    add_test(NAME f2018_source_style_interface_scope COMMAND ${Python3_EXECUTABLE} -B
        ${CMAKE_CURRENT_SOURCE_DIR}/test_fortran_source_style.py)
    if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
        add_test(NAME f2018_required_file_errors COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/check_required_file_errors.py ${CMAKE_Fortran_COMPILER})
        add_test(NAME f2018_numeric_literals COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/check_numeric_literals.py ${CMAKE_Fortran_COMPILER})
        add_test(NAME f2018_bndinv_interfaces COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/check_bndinv_interface.py ${CMAKE_Fortran_COMPILER})
    endif()
    add_test(NAME f2018_mcdhf_source_layout COMMAND "${Python3_EXECUTABLE}" -B
        "${PROJECT_SOURCE_DIR}/test/rmcdhf/check_source_layout.py" "${PROJECT_SOURCE_DIR}" "${PROJECT_BINARY_DIR}")
    add_test(NAME f2018_mcdhf_source_rejections COMMAND "${Python3_EXECUTABLE}" -B
        "${PROJECT_SOURCE_DIR}/test/rmcdhf/test_source_layout.py" -v)
    if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
        add_test(NAME f2018_qed_boundary COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/check_qed_boundary.py ${CMAKE_Fortran_COMPILER}
            "${Fortran_MODULE_DIRECTORY_root}/relatom_base" $<TARGET_FILE:relatom_base>)
        set_tests_properties(f2018_numeric_literals f2018_qed_boundary PROPERTIES TIMEOUT 60)
    endif()
endif()
add_executable(test.f2018_array_memory array_memory.f90)
target_link_libraries_Fortran(test.f2018_array_memory PRIVATE core relatom_base)
add_test(NAME f2018_array_memory COMMAND test.f2018_array_memory)
add_executable(test.f2018_breit_angular_limits breit_angular_limits.f90)
target_link_libraries_Fortran(test.f2018_breit_angular_limits PRIVATE rci_common spin_angular breit_angular_support core relatom_base)
add_test(NAME f2018_breit_angular_limits COMMAND test.f2018_breit_angular_limits
    "${CMAKE_CURRENT_SOURCE_DIR}/breit_kernel_reference.txt")

add_executable(test.f2018_breit_powers breit_power_cache.f90)
target_link_libraries_Fortran(test.f2018_breit_powers PRIVATE rci_common core relatom_base)
add_test(NAME f2018_breit_powers COMMAND test.f2018_breit_powers)

add_executable(test.f2018_breit_tables breit_table_limits.F90)
target_link_libraries_Fortran(test.f2018_breit_tables PRIVATE rci_common core relatom_base)
add_test(NAME f2018_breit_tables COMMAND ${Python3_EXECUTABLE}
    ${CMAKE_CURRENT_SOURCE_DIR}/check_breit_tables.py $<TARGET_FILE:test.f2018_breit_tables>)
if(TARGET mpi_module)
    get_target_property(breit_app ci-solver_mpi SOURCE_DIR)
    add_executable(test.f2018_breit_tables_mpi breit_table_limits.F90
        "${breit_app}/tabulate_breit_integrals_1_mpi.f90" "${breit_app}/tabulate_breit_integrals_2_mpi.f90")
    set_fortran_module_path(test.f2018_breit_tables_mpi)
    target_compile_definitions(test.f2018_breit_tables_mpi PRIVATE CI_MPI)
    target_link_libraries_Fortran(test.f2018_breit_tables_mpi PRIVATE mpi_module rci_common core relatom_base)
    add_test(NAME f2018_breit_tables_mpi COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_breit_tables.py ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2
        ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test.f2018_breit_tables_mpi> ${MPIEXEC_POSTFLAGS})
    set_tests_properties(f2018_breit_tables_mpi PROPERTIES TIMEOUT 90 PROCESSORS 2)
endif()

add_executable(test.f2018_hydrogenic_limits hydrogenic_limits.f90
    "${PROJECT_SOURCE_DIR}/src/apps/wfn-estimator/hydrogenic_screening.f90"
    "${PROJECT_SOURCE_DIR}/src/apps/wfn-estimator/initial_orbital_selection.f90"
    "${PROJECT_SOURCE_DIR}/src/apps/wfn-estimator/initial_orbital_source.f90"
    "${PROJECT_SOURCE_DIR}/src/apps/wfn-estimator/estimate_hydrogenic_orbitals.f90")
set_fortran_module_path(test.f2018_hydrogenic_limits)
target_link_libraries_Fortran(test.f2018_hydrogenic_limits PRIVATE rmcdhf_common rci_common core relatom_base)
add_test(NAME f2018_hydrogenic_limits COMMAND test.f2018_hydrogenic_limits
    "${CMAKE_CURRENT_SOURCE_DIR}/hydrogenic_reference.txt")
add_test(NAME f2018_hydrogenic_empty COMMAND test.f2018_hydrogenic_limits
    "${CMAKE_CURRENT_SOURCE_DIR}/hydrogenic_reference.txt" empty)
set_tests_properties(f2018_hydrogenic_empty PROPERTIES PASS_REGULAR_EXPRESSION "Dirac orbital: empty radial support")

add_executable(test.f2018_solver_dimensions solver_dimension_limits.f90)
target_link_libraries_Fortran(test.f2018_solver_dimensions PRIVATE core relatom_base)
add_test(NAME f2018_solver_dimensions COMMAND ${Python3_EXECUTABLE}
    ${CMAKE_CURRENT_SOURCE_DIR}/check_solver_dimensions.py $<TARGET_FILE:test.f2018_solver_dimensions>)

foreach(suffix IN ITEMS "" "_mpi")
    if(suffix AND NOT TARGET mpi_module)
        continue()
    endif()
    if(suffix)
        set(app "${PROJECT_SOURCE_DIR}/src/apps/ci-solver/mpi")
    else()
        set(app "${PROJECT_SOURCE_DIR}/src/apps/ci-solver/serial")
    endif()
    set(target test.f2018_ci_workspace_rejection${suffix})
    add_executable(${target} ci_workspace_rejection.F90 "${app}/open_mixing_output${suffix}.f90"
        "${app}/read_ci_mixing_coefficients${suffix}.f90")
    set_fortran_module_path(${target})
    target_link_libraries_Fortran(${target} PRIVATE core relatom_base)
    if(suffix)
        target_compile_definitions(${target} PRIVATE CI_MPI)
        target_link_libraries_Fortran(${target} PRIVATE mpi_module davidson_eigensolver)
        add_test(NAME f2018_ci_workspace_rejection_mpi COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/check_solver_dimensions.py --reject ${MPIEXEC_EXECUTABLE}
            ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS} $<TARGET_FILE:${target}> ${MPIEXEC_POSTFLAGS})
        set_tests_properties(f2018_ci_workspace_rejection_mpi PROPERTIES TIMEOUT 75 PROCESSORS 2)
    else()
        add_test(NAME f2018_ci_workspace_rejection COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/check_solver_dimensions.py --reject $<TARGET_FILE:${target}>)
    endif()
endforeach()

add_executable(test.f2018_sparse_offset_counts sparse_offset_counts.f90)
target_link_libraries_Fortran(test.f2018_sparse_offset_counts PRIVATE rci_common core relatom_base)
add_test(NAME f2018_sparse_offset_counts COMMAND test.f2018_sparse_offset_counts)
add_executable(test.f2018_rci_restart_position rci_restart_position.f90)
target_link_libraries_Fortran(test.f2018_rci_restart_position PRIVATE rci_common core relatom_base)
add_test(NAME f2018_rci_restart_position COMMAND test.f2018_rci_restart_position)
set_tests_properties(f2018_rci_restart_position PROPERTIES TIMEOUT 30)
if(Python3_Interpreter_FOUND)
    add_executable(test.f2018_mixing_output mixing_output_contracts.F90 mixing_file_limit.c)
    target_link_libraries_Fortran(test.f2018_mixing_output PRIVATE core relatom_base)
    add_test(NAME f2018_mixing_output COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_mixing_output.py $<TARGET_FILE:test.f2018_mixing_output>)
    if(TARGET mpi_module)
        add_executable(test.f2018_mixing_output_mpi mixing_output_contracts.F90 mixing_file_limit.c)
        target_compile_definitions(test.f2018_mixing_output_mpi PRIVATE CHECK_MPI)
        target_link_libraries_Fortran(test.f2018_mixing_output_mpi PRIVATE core relatom_base mpi_module)
        add_test(NAME f2018_mixing_output_mpi COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/check_mixing_output.py ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2
            ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test.f2018_mixing_output_mpi> ${MPIEXEC_POSTFLAGS})
        set_tests_properties(f2018_mixing_output_mpi PROPERTIES TIMEOUT 90 PROCESSORS 2)
    endif()
    set_tests_properties(f2018_mixing_output PROPERTIES TIMEOUT 30)
endif()
target_link_libraries_Fortran(test.f2018_nmtejj PRIVATE spin_angular relatom_base)
if(Python3_Interpreter_FOUND)
    add_test(NAME f2018_nmtejj_parity
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_nmtejj.py
        $<TARGET_FILE:test.f2018_nmtejj>)
endif()

if(Python3_Interpreter_FOUND)
    add_executable(test.f2018_interp interp_contracts.f90
        "${PROJECT_SOURCE_DIR}/src/lib/core/aitken_interpolation.f90")
    target_link_libraries_Fortran(test.f2018_interp PRIVATE relatom_base)
    gnu_test_compile_options(test.f2018_interp PRIVATE -finit-integer=999999 -fcheck=all)
    add_test(NAME f2018_interp_contracts COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/check_interp.py $<TARGET_FILE:test.f2018_interp>)
    set_tests_properties(f2018_interp_contracts PROPERTIES TIMEOUT 60)
    foreach(driver acceptance first_sweep matrix_warnings)
        add_test(NAME f2018_${driver}_driver COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/test_${driver}.py)
    endforeach()
endif()

# Exercise the actual MATRIX entry points with controlled assembly/eigensolver
# seams. Each executable has its own production modules and saved FIRST state.
foreach(variant mcdhf mcdhf_mpi)
    if(variant MATCHES "_mpi$" AND NOT TARGET mpi_module)
        continue()
    endif()
    set(app "${PROJECT_SOURCE_DIR}/src/apps/mcdhf/serial")
    set(matrix solve_hamiltonian_blocks)
    if(variant MATCHES "_mpi$")
        set(app "${PROJECT_SOURCE_DIR}/src/apps/mcdhf/mpi")
        set(matrix solve_hamiltonian_blocks_mpi)
    endif()
    set(target test.f2018_ci_${variant})
    add_executable(${target} ci_damping.F90 ci_damping_doubles.F90 "${app}/${matrix}.f90")
    set_property(TARGET ${target} PROPERTY Fortran_MODULE_DIRECTORY "${Fortran_MODULE_DIRECTORY_root}/${target}")
    target_link_libraries_Fortran(${target} PRIVATE rmcdhf_common core relatom_base)
    gnu_test_compile_options(${target} PRIVATE -fcheck=all -fbacktrace)
    if(variant STREQUAL "mcdhf_mpi")
        add_executable(test.f2018_davidson_mcdhf_mpi davidson_mcdhf.F90
            "${PROJECT_SOURCE_DIR}/src/diagnostics/apps/mcdhf/mpi/diagonalize_hamiltonian_block_mpi.f90")
        target_compile_definitions(test.f2018_davidson_mcdhf_mpi PRIVATE CI_MPI)
        set_fortran_module_path(test.f2018_davidson_mcdhf_mpi)
        target_link_libraries_Fortran(test.f2018_davidson_mcdhf_mpi PRIVATE
            rmcdhf_common_observed mpi_module_observed davidson_eigensolver_observed core_observed relatom_base)
        add_test(NAME f2018_davidson_mcdhf_mpi COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/check_davidson_mcdhf.py ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2
            ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test.f2018_davidson_mcdhf_mpi> ${MPIEXEC_POSTFLAGS})
        set_tests_properties(f2018_davidson_mcdhf_mpi PROPERTIES TIMEOUT 120 PROCESSORS 2)
        target_compile_definitions(${target} PRIVATE CI_INDEXED)
        target_sources(${target} PRIVATE "${app}/rmcdhf_mcp_io.f90" "${app}/mcp_density_contractions.f90")
    else()
        add_executable(test.f2018_davidson_mcdhf davidson_mcdhf.F90
            "${app}/serial_mpi_context.f90" "${PROJECT_SOURCE_DIR}/src/diagnostics/apps/mcdhf/serial/diagonalize_hamiltonian_block.f90")
        set_fortran_module_path(test.f2018_davidson_mcdhf)
        target_link_libraries_Fortran(test.f2018_davidson_mcdhf PRIVATE
            rmcdhf_common_observed davidson_eigensolver_observed core_observed relatom_base)
        add_test(NAME f2018_davidson_mcdhf COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/check_davidson_mcdhf.py --serial $<TARGET_FILE:test.f2018_davidson_mcdhf>)
        set_tests_properties(f2018_davidson_mcdhf PROPERTIES TIMEOUT 120)
    endif()
    if(variant MATCHES "_mpi$")
        target_compile_definitions(${target} PRIVATE CI_MPI)
        target_link_libraries_Fortran(${target} PRIVATE mpi_module)
        foreach(ranks 1 2 4)
            add_test(NAME f2018_ci_damping_${variant}_${ranks}
                COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${ranks}
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:${target}> ${MPIEXEC_POSTFLAGS})
            set(fixture_dir "${CMAKE_CURRENT_BINARY_DIR}/ci-damping-${variant}-${ranks}")
            file(MAKE_DIRECTORY "${fixture_dir}")
            set_tests_properties(f2018_ci_damping_${variant}_${ranks} PROPERTIES
                TIMEOUT 60 PROCESSORS ${ranks} WORKING_DIRECTORY "${fixture_dir}")
        endforeach()
    else()
        target_sources(${target} PRIVATE "${app}/serial_mpi_context.f90")
        add_test(NAME f2018_ci_damping_${variant} COMMAND ${target})
        set(fixture_dir "${CMAKE_CURRENT_BINARY_DIR}/ci-damping-${variant}")
        file(MAKE_DIRECTORY "${fixture_dir}")
        set_tests_properties(f2018_ci_damping_${variant} PROPERTIES TIMEOUT 30 WORKING_DIRECTORY "${fixture_dir}")
    endif()
    set(negative_args $<TARGET_FILE:${target}>)
    set(negative_ranks 1)
    if(variant MATCHES "_mpi$")
        set(negative_ranks 2)
        set(negative_args ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${negative_ranks}
            ${MPIEXEC_PREFLAGS} $<TARGET_FILE:${target}> ${MPIEXEC_POSTFLAGS})
    endif()
    add_test(NAME f2018_ci_zero_norm_${variant} COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_CURRENT_SOURCE_DIR}/check_ci_zero_norm.py" ${negative_args})
    set_tests_properties(f2018_ci_zero_norm_${variant} PROPERTIES TIMEOUT 60 PROCESSORS ${negative_ranks})
endforeach()

if(TARGET mpi_module AND Python3_Interpreter_FOUND)
    if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
        add_test(NAME f2018_worker_output COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/check_worker_output.py ${CMAKE_Fortran_COMPILER}
            ${MPI_Fortran_COMPILER} ${MPIEXEC_EXECUTABLE} ${PROJECT_BINARY_DIR}/src/lib/version)
        set_tests_properties(f2018_worker_output PROPERTIES TIMEOUT 90 PROCESSORS 2)
    endif()
    add_executable(test.f2018_sparse_empty_rank sparse_empty_rank.f90)
    set_property(TARGET test.f2018_sparse_empty_rank PROPERTY Fortran_MODULE_DIRECTORY
        "${Fortran_MODULE_DIRECTORY_root}/test.f2018_sparse_empty_rank")
    target_link_libraries_Fortran(test.f2018_sparse_empty_rank PRIVATE rangular_diagnostics core_observed relatom_base mpi_module_observed)
    # Poison uninitialized local integers only in this diagnostic fixture.
    gnu_test_compile_options(test.f2018_sparse_empty_rank PRIVATE -finit-integer=-999999 -fcheck=all)
    file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/sparse-empty-rank")
    add_test(NAME f2018_sparse_empty_rank COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2
        ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test.f2018_sparse_empty_rank> ${MPIEXEC_POSTFLAGS})
    set_tests_properties(f2018_sparse_empty_rank PROPERTIES TIMEOUT 30 PROCESSORS 2
        WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/sparse-empty-rank")
    file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/sparse-empty-rank-4")
    add_test(NAME f2018_sparse_empty_rank_4 COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 4
        ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test.f2018_sparse_empty_rank> ${MPIEXEC_POSTFLAGS})
    set_tests_properties(f2018_sparse_empty_rank_4 PROPERTIES TIMEOUT 30 PROCESSORS 4
        WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/sparse-empty-rank-4")
    add_executable(test.f2018_mpi_contracts mpi_contracts.f90)
    # AOCC reads the program_banners types referenced by mpi_utilities.mod.
    target_link_libraries_Fortran(test.f2018_mpi_contracts PRIVATE mpi_module core relatom_base)
    foreach(ranks 1 2 4)
        add_test(NAME f2018_mpi_contracts_${ranks}
            COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${ranks}
            ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test.f2018_mpi_contracts> ${MPIEXEC_POSTFLAGS})
        set_tests_properties(f2018_mpi_contracts_${ranks} PROPERTIES TIMEOUT 60 PROCESSORS ${ranks})
    endforeach()
    foreach(ranks 2 4)
        add_test(NAME f2018_mpi_count_overflow_${ranks}
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_mpi_count_failure.py
            ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${ranks} ${MPIEXEC_PREFLAGS}
            $<TARGET_FILE:test.f2018_mpi_contracts> ${MPIEXEC_POSTFLAGS} overflow)
        set_tests_properties(f2018_mpi_count_overflow_${ranks} PROPERTIES TIMEOUT 30 PROCESSORS ${ranks})
    endforeach()
    if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
        set(interface_includes)
        foreach(directory IN LISTS MPI_Fortran_INCLUDE_PATH)
            list(APPEND interface_includes "-I${directory}")
        endforeach()
        add_test(NAME f2018_interface_rejections
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_interface_rejections.py
            ${CMAKE_Fortran_COMPILER} "${Fortran_MODULE_DIRECTORY_root}/relatom_base"
            "${Fortran_MODULE_DIRECTORY_root}/mpi_module" ${interface_includes})
    endif()
    add_executable(test.f2018_system_paths system_paths.f90)
    target_link_libraries_Fortran(test.f2018_system_paths PRIVATE mpi_module core relatom_base)
    add_test(NAME f2018_system_paths
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_system_paths.py
        $<TARGET_FILE:test.f2018_system_paths>)
endif()

# Input failure tests call the production routines with valid, empty and
# truncated records; a single damaged MPI rank must abort without a barrier.
if(Python3_Interpreter_FOUND)
    if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
        add_test(NAME f2018_input_precision
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_input_precision.py
            ${CMAKE_Fortran_COMPILER} "${Fortran_MODULE_DIRECTORY_root}/relatom_base")
        set_tests_properties(f2018_input_precision PROPERTIES TIMEOUT 60)
    endif()
    if(TARGET mcdhf)
        get_target_property(app mcdhf SOURCE_DIR)
        set(target test.mcp_io_mcdhf)
        add_executable(${target} mcp_reader_io.F90 mcp_angular_doubles.f90
            "${app}/connect_mcp_files.f90" "${app}/serial_mpi_context.f90"
            "${PROJECT_SOURCE_DIR}/src/diagnostics/apps/mcdhf/serial/assemble_orbital_potential_coefficients.f90")
        set_property(TARGET ${target} PROPERTY Fortran_MODULE_DIRECTORY "${Fortran_MODULE_DIRECTORY_root}/${target}")
        target_link_libraries_Fortran(${target} PRIVATE rmcdhf_common_observed core_observed relatom_base)
        gnu_test_compile_options(${target} PRIVATE -fcheck=all -fbacktrace -finit-integer=0)
        add_test(NAME f2018_mcp_io_mcdhf
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_mcp_io.py $<TARGET_FILE:${target}>)
        set_tests_properties(f2018_mcp_io_mcdhf PROPERTIES TIMEOUT 240)
    endif()
    foreach(variant biorthtransform biorthtransform_mpi)
        if(NOT TARGET ${variant})
            continue()
        endif()
        set(target test.csf_record_${variant})
        add_executable(${target} csf_record_io.F90
            "${PROJECT_SOURCE_DIR}/test/descriptor_oracle/${variant}/lodcslBio.f90"
            "${PROJECT_SOURCE_DIR}/test/descriptor_oracle/${variant}/lodcslBio_I.f90")
        set_fortran_module_path(${target})
        target_link_libraries_Fortran(${target} PRIVATE csf_text_oracle relatom_base core)
        gnu_test_compile_options(${target} PRIVATE -fcheck=all -fbacktrace)
        set(mpi_arguments)
        if(variant MATCHES "_mpi$")
            target_compile_definitions(${target} PRIVATE MCP_MPI)
            target_link_libraries_Fortran(${target} PRIVATE mpi_module)
            set(mpi_arguments --mpiexec "${MPIEXEC_EXECUTABLE}")
        endif()
        add_test(NAME f2018_csf_record_${variant}
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_csf_record_io.py
            $<TARGET_FILE:${target}> ${mpi_arguments})
        set_tests_properties(f2018_csf_record_${variant} PROPERTIES TIMEOUT 90)
        if(variant MATCHES "_mpi$")
            set_tests_properties(f2018_csf_record_${variant} PROPERTIES PROCESSORS 2)
        endif()
    endforeach()
    if(TARGET mpi_module)
        add_executable(test.cpath_io cpath_io.f90)
        target_link_libraries_Fortran(test.cpath_io PRIVATE mpi_module core relatom_base)
        add_test(NAME f2018_cpath_io_mpi
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_cpath_io.py
            "${MPIEXEC_EXECUTABLE}" $<TARGET_FILE:test.cpath_io>)
        set_tests_properties(f2018_cpath_io_mpi PROPERTIES TIMEOUT 60 PROCESSORS 4)
    endif()
endif()
