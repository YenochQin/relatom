add_subdirectory(descriptor_oracle)
# Test executables stay in build/test; application paths use target expressions.
unset(CMAKE_RUNTIME_OUTPUT_DIRECTORY)

# Catch implicit interfaces in the GNU diagnostic and release tests.
if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    set(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -Werror=implicit-interface -Werror=implicit-procedure")
endif()

# Check lib92 routines -- this currently acts as a simple integration test,
# making sure that everything actually got compiled properly. The test checks
# that the QUAD routine from lib92 actually produces reasonable numbers.
add_executable(test.core_quadrature
    core_quadrature.f90
)
target_link_libraries_Fortran(test.core_quadrature PUBLIC relatom_base core)
add_test(core_quadrature test.core_quadrature)

add_executable(test.nms_radial ris4/nms_radial.f90
    ../src/apps/isotope/common/isotope_radial_factors.f90
    ../src/apps/isotope/common/normal_mass_shift_radial_integral.f90)
target_link_libraries_Fortran(test.nms_radial PRIVATE core relatom_base)
add_test(NAME nms_radial COMMAND test.nms_radial)

add_executable(test.single_subshell_tensor single_subshell_tensor.f90)
target_link_libraries_Fortran(test.single_subshell_tensor PUBLIC spin_angular core relatom_base)
add_test(NAME single_subshell_tensor COMMAND test.single_subshell_tensor)

add_executable(test.tensor_pair tensor_pair.f90)
target_link_libraries_Fortran(test.tensor_pair PRIVATE spin_angular core relatom_base)
add_test(NAME tensor_pair COMMAND test.tensor_pair)

set(config_fixture "${CMAKE_CURRENT_SOURCE_DIR}/application_config.toml")
add_executable(test.config_probe config_probe.f90 ../src/apps/mcdhf/serial/read_eol_level_weights.f90)
set_fortran_module_path(test.config_probe)
target_link_libraries_Fortran(test.config_probe PRIVATE rmcdhf_common core relatom_base)
add_test(NAME config_fields COMMAND test.config_probe -c "${config_fixture}")
set(config_programs)
set(config_mpi_programs)
foreach(app IN ITEMS spin-angular wfn-estimator mcdhf ci-solver jj2lsj_omp hyperfine isotope gj
        radial-density biorthtransform transition transition_phase isotope-line-shift nucleus
        wavefunction-quality wfn-merge)
    if(TARGET ${app})
        add_test(NAME config_${app} COMMAND ${app} --check-config "${config_fixture}")
        list(APPEND config_programs $<TARGET_FILE:${app}>)
        set_tests_properties(config_${app} PROPERTIES PASS_REGULAR_EXPRESSION "configuration for conf=as2" TIMEOUT 15)
    endif()
    if(TARGET ${app}_mpi AND MPIEXEC_EXECUTABLE)
        list(APPEND config_mpi_programs $<TARGET_FILE:${app}_mpi>)
        add_test(NAME config_${app}_mpi COMMAND "${MPIEXEC_EXECUTABLE}" ${MPIEXEC_NUMPROC_FLAG} 2
            ${MPIEXEC_PREFLAGS} $<TARGET_FILE:${app}_mpi> ${MPIEXEC_POSTFLAGS} --check-config "${config_fixture}")
        set_tests_properties(config_${app}_mpi PROPERTIES PASS_REGULAR_EXPRESSION "configuration for conf=as2"
            TIMEOUT 45 PROCESSORS 2)
    endif()
endforeach()
foreach(app IN ITEMS wfn-estimator mcdhf transition)
    if(TARGET ${app}_diag)
        set(report_fixture "${CMAKE_CURRENT_SOURCE_DIR}/diagnostic_config.toml")
        if(app STREQUAL "mcdhf")
            add_test(NAME config_reports_${app} COMMAND ${app}_diag --check-config "${report_fixture}")
            add_test(NAME config_reject_reports_${app} COMMAND ${app} --check-config "${report_fixture}")
        else()
            add_test(NAME config_reports_${app} COMMAND ${app}_diag --check-config "${config_fixture}")
            add_test(NAME config_reject_reports_${app} COMMAND ${app}_diag --check-config "${report_fixture}")
        endif()
        set_tests_properties(config_reject_reports_${app} PROPERTIES WILL_FAIL TRUE TIMEOUT 15)
    endif()
endforeach()
if(TARGET mcdhf_mpi AND MPIEXEC_EXECUTABLE)
    add_executable(test.config_ci_probe config_ci_probe.f90)
    target_link_libraries_Fortran(test.config_ci_probe PRIVATE rci_common mpi_module core relatom_base)
    add_test(NAME config_ci_fields_mpi COMMAND "${MPIEXEC_EXECUTABLE}" ${MPIEXEC_NUMPROC_FLAG} 2
        ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test.config_ci_probe> ${MPIEXEC_POSTFLAGS} -c "${config_fixture}")
    set_tests_properties(config_ci_fields_mpi PROPERTIES TIMEOUT 45 PROCESSORS 2)
    add_test(NAME config_reject_mpi COMMAND "${MPIEXEC_EXECUTABLE}" ${MPIEXEC_NUMPROC_FLAG} 2
        ${MPIEXEC_PREFLAGS} $<TARGET_FILE:mcdhf_mpi> ${MPIEXEC_POSTFLAGS} --check-config
        "${CMAKE_CURRENT_SOURCE_DIR}/config_conflict.toml")
    set_tests_properties(config_reject_mpi PROPERTIES WILL_FAIL TRUE TIMEOUT 45 PROCESSORS 2)
endif()

add_executable(test.shared_grid_capacity shared_grid_capacity.f90)
target_link_libraries_Fortran(test.shared_grid_capacity PRIVATE rmcdhf_common core relatom_base)
add_test(NAME shared_grid_capacity COMMAND test.shared_grid_capacity)

add_executable(test.binary_writer binary_stream_writer_test.f90)
target_link_libraries_Fortran(test.binary_writer PRIVATE core relatom_base)
add_executable(test.binary_reader binary_stream_reader.c)
add_executable(test.angular_stream angular_stream.c)
add_executable(test.biorthogonal_stream biorthogonal_stream.c)
add_executable(test.isotope_stream ris4/isotope_stream.c)

add_executable(test.isotope_fixed_groups ris4/isotope_fixed_groups_test.f90
    ../src/apps/isotope/common/isotope_shift_options.f90
    ../src/apps/isotope/common/isotope_group_storage.f90
    ../src/apps/isotope/common/isotope_fixed_groups.f90
    ../src/apps/isotope/common/field_shift_contraction.f90)
target_link_libraries_Fortran(test.isotope_fixed_groups PRIVATE core relatom_base)
add_test(NAME isotope_fixed_groups COMMAND test.isotope_fixed_groups)

add_executable(test.isotope_mass_shift_units ris4/mass_shift_units.f90
    ../src/apps/isotope/common/isotope_mass_shift_report.f90)
target_link_libraries_Fortran(test.isotope_mass_shift_units PRIVATE relatom_base)
add_test(NAME isotope_mass_shift_units COMMAND test.isotope_mass_shift_units)

add_executable(test.sms_contraction ris4/sms_contraction_test.f90
    ../src/apps/isotope/common/isotope_shift_options.f90
    ../src/apps/isotope/common/sms_contraction.f90)
set_fortran_module_path(test.sms_contraction)
target_link_libraries_Fortran(test.sms_contraction PRIVATE relatom_base)
add_test(NAME sms_contraction COMMAND test.sms_contraction)

add_executable(test.sms_cache_contraction ris4/sms_cache_contraction_test.f90
    ../src/apps/isotope/common/isotope_shift_options.f90
    ../src/apps/isotope/common/sms_contraction.f90
    ../src/apps/isotope/common/isotope_group_storage.f90
    ../src/apps/isotope/common/isotope_fixed_groups.f90
    ../src/apps/isotope/common/open_isotope_shift_angular_cache.f90
    ../src/apps/isotope/common/isotope_sms_terms.f90
    ../src/apps/isotope/common/calculate_specific_mass_shift.f90
    ../src/apps/isotope/common/read_specific_mass_shift.f90)
target_link_libraries_Fortran(test.sms_cache_contraction PRIVATE spin_angular core relatom_base)
file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/sms-cache")
add_test(NAME sms_cache_contraction COMMAND test.sms_cache_contraction
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/sms-cache")

if(TARGET angular_runtime)
    foreach(binding IN ITEMS producer observed)
        add_executable(test.angular_collectors_${binding} rangular/collector_checks.f90
            rangular/collector_${binding}.f90)
        set_target_properties(test.angular_collectors_${binding} PROPERTIES Fortran_MODULE_DIRECTORY
            "${Fortran_MODULE_DIRECTORY_root}/test.angular_collectors_${binding}")
        if(binding STREQUAL "producer")
            target_link_libraries_Fortran(test.angular_collectors_${binding} PRIVATE angular_runtime relatom_base)
        else()
            target_link_libraries_Fortran(test.angular_collectors_${binding} PRIVATE spin_angular_observed breit_angular_support_observed core_observed relatom_base)
        endif()
        add_test(NAME angular_collectors_${binding} COMMAND test.angular_collectors_${binding})
    endforeach()
endif()

add_executable(test.isotope_output_rank ris4/isotope_output_rank_test.f90)
target_link_libraries_Fortran(test.isotope_output_rank PRIVATE spin_angular_observed core_observed relatom_base)
add_test(NAME isotope_output_rank COMMAND test.isotope_output_rank)

add_executable(test.isotope_direct_blocks ris4/isotope_direct_blocks_test.f90
    ../src/apps/isotope/mpi/isotope_direct_blocks.f90)
target_link_libraries_Fortran(test.isotope_direct_blocks PRIVATE core relatom_base)
add_test(NAME isotope_direct_blocks COMMAND test.isotope_direct_blocks)

add_executable(test.isotope_pair_filter ris4/isotope_pair_filter_test.f90
    ../src/apps/isotope/mpi/isotope_pair_filter.f90)
target_link_libraries_Fortran(test.isotope_pair_filter PRIVATE core relatom_base)
add_test(NAME isotope_pair_filter COMMAND test.isotope_pair_filter)

add_executable(test.ci_storage_plan ci_storage_plan_test.f90)
target_link_libraries_Fortran(test.ci_storage_plan PRIVATE rci_common_observed core_observed relatom_base)
add_test(NAME ci_storage_plan COMMAND test.ci_storage_plan)

add_executable(test.biorthogonal_closed_group biorthogonal_closed_group.f90)
target_link_libraries_Fortran(test.biorthogonal_closed_group PRIVATE biorthogonal_common core relatom_base)
add_test(NAME biorthogonal_closed_group COMMAND test.biorthogonal_closed_group)

add_executable(test.biorthogonal_sort biorthogonal_sort.f90)
target_link_libraries_Fortran(test.biorthogonal_sort PRIVATE biorthogonal_common_observed core_observed relatom_base)
add_test(NAME biorthogonal_sort COMMAND test.biorthogonal_sort)
add_test(NAME biorthogonal_sort_segmented COMMAND test.biorthogonal_sort segmented)
foreach(mode IN ITEMS zero limit)
    add_test(NAME biorthogonal_sort_${mode} COMMAND test.biorthogonal_sort ${mode})
    set_tests_properties(biorthogonal_sort_${mode} PROPERTIES
        PASS_REGULAR_EXPRESSION "Invalid biorthogonal transfer label")
endforeach()
add_test(NAME biorthogonal_sort_overlap COMMAND test.biorthogonal_sort overlap)
add_test(NAME biorthogonal_sort_exact COMMAND test.biorthogonal_sort exact)
add_test(NAME biorthogonal_sort_short COMMAND test.biorthogonal_sort short)
set_tests_properties(biorthogonal_sort_short PROPERTIES
    PASS_REGULAR_EXPRESSION "Insufficient biorthogonal counting sort budget")
add_test(NAME biorthogonal_sort_budget COMMAND test.biorthogonal_sort budget)
set_tests_properties(biorthogonal_sort_budget PROPERTIES
    ENVIRONMENT "RELATOM_ANGULAR_SORT_MIB=1;RELATOM_MEMORY_POLICY=fixed"
    PASS_REGULAR_EXPRESSION "Insufficient biorthogonal counting sort budget")

add_executable(test.transition_rate_cutoff transition_rate_cutoff.f90)
target_link_libraries_Fortran(test.transition_rate_cutoff PRIVATE transition_common relatom_base)
add_test(NAME transition_rate_cutoff COMMAND test.transition_rate_cutoff)

add_executable(test.transition_bessel transition_bessel.f90)
target_link_libraries_Fortran(test.transition_bessel PRIVATE transition_common_observed core_observed relatom_base)
add_test(NAME transition_bessel COMMAND test.transition_bessel)

add_executable(test.transition_directory transition_directory.f90)
target_link_libraries_Fortran(test.transition_directory PRIVATE transition_common core relatom_base)
add_test(NAME transition_directory COMMAND test.transition_directory)
foreach(case IN ITEMS interior partition count digest empty excess csfs decreasing truncated)
    add_test(NAME transition_directory_bad_${case} COMMAND test.transition_directory ${case})
endforeach()
set_tests_properties(transition_directory_bad_interior PROPERTIES PASS_REGULAR_EXPRESSION "Mixing block J mismatch")
set_tests_properties(transition_directory_bad_partition PROPERTIES PASS_REGULAR_EXPRESSION "Invalid mixing block partition")
set_tests_properties(transition_directory_bad_count transition_directory_bad_digest PROPERTIES
    PASS_REGULAR_EXPRESSION "Mixing dimensions or digest")

set_tests_properties(transition_directory_bad_empty transition_directory_bad_excess PROPERTIES
    PASS_REGULAR_EXPRESSION "Invalid transition block count")
set_tests_properties(transition_directory_bad_csfs PROPERTIES PASS_REGULAR_EXPRESSION "Invalid transition CSF count")
set_tests_properties(transition_directory_bad_decreasing PROPERTIES PASS_REGULAR_EXPRESSION "Invalid mixing block partition")
set_tests_properties(transition_directory_bad_truncated PROPERTIES PASS_REGULAR_EXPRESSION "Invalid mixing block directory")

add_executable(test.transition_boundaries transition_boundaries.f90)
target_link_libraries_Fortran(test.transition_boundaries PRIVATE transition_common core relatom_base)
foreach(case IN ITEMS capacity zero staging seal)
    add_test(NAME transition_boundary_${case} COMMAND test.transition_boundaries ${case})
endforeach()
set_tests_properties(transition_boundary_zero PROPERTIES TIMEOUT 5
    PASS_REGULAR_EXPRESSION "Uninitialized transition angular workspace")

add_executable(test.transition_sort transition_sort.f90)
target_link_libraries_Fortran(test.transition_sort PRIVATE transition_common core relatom_base)
add_test(NAME transition_sort COMMAND test.transition_sort)
add_test(NAME transition_sort_bad_capacity COMMAND test.transition_sort --check-config
    "${CMAKE_CURRENT_SOURCE_DIR}/invalid_transition_batch.toml")
set_tests_properties(transition_sort_bad_capacity PROPERTIES PASS_REGULAR_EXPRESSION "transition.batch_size")
foreach(case IN ITEMS label initial final endpoint)
    add_test(NAME transition_sort_bad_${case} COMMAND test.transition_sort ${case})
    set_tests_properties(transition_sort_bad_${case} PROPERTIES
        PASS_REGULAR_EXPRESSION "Invalid (scratch orbital label|orbital mapping or radial endpoint)")
endforeach()
foreach(case IN ITEMS length group zero partial nan_resident nan_disk)
    add_test(NAME transition_sort_bad_${case} COMMAND test.transition_sort ${case})
endforeach()
set_tests_properties(transition_sort_bad_length PROPERTIES PASS_REGULAR_EXPRESSION "Inconsistent scratch length")
set_tests_properties(transition_sort_bad_group PROPERTIES PASS_REGULAR_EXPRESSION "Group overrun on scratch replay")
set_tests_properties(transition_sort_bad_zero PROPERTIES PASS_REGULAR_EXPRESSION "Inconsistent scratch counts")
set_tests_properties(transition_sort_bad_partial PROPERTIES PASS_REGULAR_EXPRESSION "Read transition coefficients")
set_tests_properties(transition_sort_bad_nan_resident transition_sort_bad_nan_disk PROPERTIES
    PASS_REGULAR_EXPRESSION "Non-finite value on scratch replay")

if(TARGET mpi_module)
    if(MPIEXEC_EXECUTABLE)
        add_executable(test.biorthogonal_budget_mpi biorthogonal_budget_mpi_test.f90
            ../src/diagnostics/apps/biorthtransform/mpi/biorthogonal_budget_mpi.f90)
        set_fortran_module_path(test.biorthogonal_budget_mpi)
        target_link_libraries_Fortran(test.biorthogonal_budget_mpi PRIVATE biorthogonal_common_observed mpi_module_observed core_observed relatom_base)
        add_executable(test.isotope_group_collectives ris4/isotope_group_collectives_test.f90
            ../src/apps/isotope/common/isotope_shift_options.f90
            ../src/apps/isotope/common/isotope_group_storage.f90
            ../src/apps/isotope/common/isotope_fixed_groups.f90
            ../src/apps/isotope/mpi/isotope_gather.f90
            ../src/apps/isotope/mpi/isotope_group_collectives.f90)
        target_link_libraries_Fortran(test.isotope_group_collectives PRIVATE mpi_module core relatom_base)
        add_test(NAME isotope_group_collectives COMMAND "${MPIEXEC_EXECUTABLE}" ${MPIEXEC_NUMPROC_FLAG} 5
            ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test.isotope_group_collectives> ${MPIEXEC_POSTFLAGS})
        set_tests_properties(isotope_group_collectives PROPERTIES PROCESSORS 5 TIMEOUT 60 LABELS "f2018_mpi;f2018_properties")

        add_executable(test.isotope_sum_order ris4/isotope_sum_order.f90)
        target_link_libraries_Fortran(test.isotope_sum_order PRIVATE mpi_module core relatom_base)
        add_test(NAME isotope_sum_order COMMAND "${MPIEXEC_EXECUTABLE}" ${MPIEXEC_NUMPROC_FLAG} 3
            ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test.isotope_sum_order> ${MPIEXEC_POSTFLAGS} 2 126)
        set_tests_properties(isotope_sum_order PROPERTIES PROCESSORS 3 TIMEOUT 60
            PASS_REGULAR_EXPRESSION "126 [0-2] [0-2] [0-2]" LABELS "f2018_mpi;f2018_properties")

        add_executable(test.isotope_direct_rows ris4/isotope_direct_rows_test.f90
            ../src/apps/isotope/mpi/isotope_pair_filter.f90
            ../src/diagnostics/apps/isotope/mpi/isotope_representatives.f90
            ../src/apps/isotope/mpi/isotope_group_index.f90
            ../src/apps/isotope/mpi/isotope_row_storage.f90
            ../src/diagnostics/apps/isotope/mpi/isotope_direct_rows.f90)
        target_link_libraries_Fortran(test.isotope_direct_rows PRIVATE mpi_module_observed core_observed relatom_base)
        foreach(case IN ITEMS isotope_direct_rows isotope_direct_rows_d2 isotope_direct_rows_fallback)
            set(index_method d1)
            if(case STREQUAL "isotope_direct_rows_d2")
                set(index_method d2)
            endif()
            add_test(NAME ${case} COMMAND "${MPIEXEC_EXECUTABLE}" ${MPIEXEC_NUMPROC_FLAG} 2
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test.isotope_direct_rows> ${MPIEXEC_POSTFLAGS} "" "" ${index_method})
            set_tests_properties(${case} PROPERTIES PROCESSORS 2 TIMEOUT 60 LABELS "f2018_mpi;f2018_properties")
        endforeach()
        set_tests_properties(isotope_direct_rows_fallback PROPERTIES ENVIRONMENT "RELATOM_ISOTOPE_INDEX_MIB=0")

        # Verify the compact MPI messages and the complete diagnostic replies
        # with identical shared, cgroup, address-space and shortfall fixtures.
        foreach(binding IN ITEMS producer observed)
            add_executable(test.angular_memory_${binding} rangular/producer_memory.f90)
            if(binding STREQUAL "producer")
                target_link_libraries_Fortran(test.angular_memory_${binding} PRIVATE
                    angular_mpi_runtime angular_runtime relatom_base)
            else()
                target_link_libraries_Fortran(test.angular_memory_${binding} PRIVATE mpi_module_observed core_observed relatom_base)
            endif()
        endforeach()
        add_executable(test.mpi_memory_budget mpi_memory_budget_probe.f90
            ../src/apps/spin-angular/mpi/angular_block_request.f90
            ../src/diagnostics/apps/spin-angular/mpi/angular_sort_budget_mpi.f90
            ../src/diagnostics/apps/mcdhf/mpi/rmcdhf_mcp_io.f90
            ../src/diagnostics/apps/mcdhf/mpi/mcp_density_contractions.f90)
        set_fortran_module_path(test.mpi_memory_budget)
        target_link_libraries_Fortran(test.mpi_memory_budget PRIVATE mpi_module_observed rangular_diagnostics rmcdhf_common_observed core_observed relatom_base)
        set(memory_test_dir "${CMAKE_CURRENT_BINARY_DIR}/memory")
        file(MAKE_DIRECTORY "${memory_test_dir}/fixture/job/task1" "${memory_test_dir}/fixture/job/task10")
        file(WRITE "${memory_test_dir}/fixture/memory.max" "max\n")
        file(WRITE "${memory_test_dir}/fixture/job/memory.max" "2000\n")
        file(WRITE "${memory_test_dir}/fixture/job/memory.current" "400\n")
        file(WRITE "${memory_test_dir}/fixture/job/task1/memory.max" "300\n")
        file(WRITE "${memory_test_dir}/fixture/job/task1/memory.current" "100\n")
        file(WRITE "${memory_test_dir}/fixture/job/task10/memory.max" "max\n")
        set(slurm_fixture "${memory_test_dir}/slurm")
        file(MAKE_DIRECTORY "${slurm_fixture}/proc/self" "${slurm_fixture}/group")
        file(WRITE "${slurm_fixture}/proc/meminfo" "MemAvailable: 4194304 kB\n")
        file(WRITE "${slurm_fixture}/proc/self/cgroup" "0::/\n")
        file(WRITE "${slurm_fixture}/proc/self/mountinfo" "1 0 0:1 / /group rw - cgroup2 cgroup2 rw\n")
        file(WRITE "${slurm_fixture}/proc/self/limits" "Max address space unlimited unlimited bytes\n")
        file(WRITE "${slurm_fixture}/group/memory.max" "max\n")
        foreach(ranks IN ITEMS 1 2 4)
            set(memory_report detail)
            if(ranks EQUAL 2)
                set(memory_report off)
            endif()
            foreach(binding IN ITEMS producer observed)
                set(case angular_memory_${binding}_${ranks})
                add_test(NAME ${case} COMMAND "${MPIEXEC_EXECUTABLE}" ${MPIEXEC_NUMPROC_FLAG} ${ranks}
                    ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test.angular_memory_${binding}> ${MPIEXEC_POSTFLAGS})
                set_tests_properties(${case} PROPERTIES TIMEOUT 45 PROCESSORS ${ranks}
                    WORKING_DIRECTORY "${memory_test_dir}"
                    ENVIRONMENT "RELATOM_MEMORY_REPORT=off;TMPDIR=${memory_test_dir}")
            endforeach()
            add_test(NAME mpi_memory_budget_${ranks} COMMAND "${MPIEXEC_EXECUTABLE}" ${MPIEXEC_NUMPROC_FLAG} ${ranks}
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test.mpi_memory_budget> ${MPIEXEC_POSTFLAGS})
            set_tests_properties(mpi_memory_budget_${ranks} PROPERTIES TIMEOUT 30 PROCESSORS ${ranks}
                WORKING_DIRECTORY "${memory_test_dir}"
                ENVIRONMENT_MODIFICATION "RELATOM_MEMORY_POLICY=unset:;SLURM_MEM_PER_CPU=unset:"
                ENVIRONMENT "SLURM_JOB_ID=123;SLURM_MEM_PER_NODE=4096;RELATOM_MEMORY_REPORT=${memory_report};OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;TMPDIR=${memory_test_dir};RELATOM_CONTRACTION_MIB=1")
        endforeach()
    endif()
    # Calls the production sparse kernels with rank-local column buffers.
    # The test supplies a checked reduction seam, so no MPI job is launched.
    add_executable(test.mpi_module_local_sparse mpi_module_local_sparse.f90)
    target_link_libraries_Fortran(test.mpi_module_local_sparse PUBLIC mpi_module relatom_base core)
    add_test(mpi_module_local_sparse test.mpi_module_local_sparse)
    set_tests_properties(mpi_module_local_sparse PROPERTIES
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
endif()

add_executable(test.radial_density_natural_orbitals
    ../src/apps/radial-density/common/natural_orbitals.f90
    radial_density/natural_orbitals_test.f90)
set_fortran_module_path(test.radial_density_natural_orbitals)
target_link_libraries_Fortran(test.radial_density_natural_orbitals PUBLIC relatom_base core)
add_test(NAME radial_density_natural_orbitals COMMAND test.radial_density_natural_orbitals)

# Prefer the shared workspace environment; standalone installations can select
# their interpreter with -DPython3_EXECUTABLE=...
if(WIN32)
    set(GRASP_GRID_TEST_PYTHON "${PROJECT_SOURCE_DIR}/../relatom-workflows/.venv/Scripts/python.exe")
else()
    set(GRASP_GRID_TEST_PYTHON "${PROJECT_SOURCE_DIR}/../relatom-workflows/.venv/bin/python")
endif()
if(EXISTS "${GRASP_GRID_TEST_PYTHON}" AND NOT Python3_EXECUTABLE)
    set(Python3_EXECUTABLE "${GRASP_GRID_TEST_PYTHON}")
endif()
if(GRASP_STRICT_ACCEPTANCE)
    find_package(Python3 REQUIRED COMPONENTS Interpreter)
else()
    find_package(Python3 COMPONENTS Interpreter)
endif()
if(Python3_Interpreter_FOUND)
    add_executable(test.config_weights f2018/level_weights.f90 descriptor_weights.f90
        ../src/apps/mcdhf/serial/read_eol_level_weights.f90)
    set_fortran_module_path(test.config_weights)
    target_link_libraries_Fortran(test.config_weights PRIVATE rmcdhf_common core relatom_base)
    add_test(NAME config_weights COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_CURRENT_SOURCE_DIR}/f2018/check_level_weights.py" $<TARGET_FILE:test.config_weights>)
    if(TARGET nucleus AND TARGET wfn-estimator)
        add_test(NAME config_files COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/test_config_files.py"
            $<TARGET_FILE:nucleus> $<TARGET_FILE:wfn-estimator> "${config_fixture}" "${CMAKE_CURRENT_BINARY_DIR}")
        set_tests_properties(config_files PROPERTIES TIMEOUT 20)
    endif()
    add_test(NAME application_source_ownership COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_CURRENT_SOURCE_DIR}/test_application_layout.py" "${PROJECT_BINARY_DIR}")
    add_test(NAME base_library_upgrade COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_CURRENT_SOURCE_DIR}/test_base_install.py" "${CMAKE_COMMAND}"
        "${PROJECT_BINARY_DIR}" "${CMAKE_Fortran_COMPILER}")
    add_test(NAME configure_toolchains COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_CURRENT_SOURCE_DIR}/test_configure_toolchains.py")
    if(TARGET csf_descriptor_build)
        add_test(NAME rust_reader_cache COMMAND "${Python3_EXECUTABLE}"
            "${CMAKE_CURRENT_SOURCE_DIR}/test_rust_cache.py" "${CMAKE_Fortran_COMPILER}" "${GRASP_RUSTC}")
    endif()
    add_executable(test.terminal_output terminal_output_probe.f90)
    target_link_libraries_Fortran(test.terminal_output PRIVATE rmcdhf_common core relatom_base)
    add_test(NAME terminal_output_layout COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_CURRENT_SOURCE_DIR}/check_terminal_output.py" $<TARGET_FILE:test.terminal_output>)
    if(config_mpi_programs)
        add_test(NAME config_entry_mpi COMMAND "${Python3_EXECUTABLE}"
            "${CMAKE_CURRENT_SOURCE_DIR}/test_toml_entry.py"
            "${MPIEXEC_EXECUTABLE}" ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS} -- ${config_mpi_programs})
        set_tests_properties(config_entry_mpi PROPERTIES TIMEOUT 360 PROCESSORS 2)
    endif()
    if(config_programs)
        add_test(NAME config_entry COMMAND "${Python3_EXECUTABLE}"
            "${CMAKE_CURRENT_SOURCE_DIR}/test_toml_entry.py" -- ${config_programs})
        set_tests_properties(config_entry PROPERTIES TIMEOUT 90)
        add_test(NAME config_no_prompts COMMAND "${Python3_EXECUTABLE}"
            "${CMAKE_CURRENT_SOURCE_DIR}/check_terminal_prompts.py" ${config_programs})
        set_tests_properties(config_no_prompts PROPERTIES TIMEOUT 45)
    endif()
    if(TARGET mcdhf_mpi AND MPIEXEC_EXECUTABLE)
        add_test(NAME config_no_prompts_mpi COMMAND "${Python3_EXECUTABLE}"
            "${CMAKE_CURRENT_SOURCE_DIR}/check_terminal_prompts.py" --mpi
            "${MPIEXEC_EXECUTABLE}" ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
            $<TARGET_FILE:mcdhf_mpi> ${MPIEXEC_POSTFLAGS})
        set_tests_properties(config_no_prompts_mpi PROPERTIES TIMEOUT 45 PROCESSORS 2)
    endif()
    add_executable(test.run_report run_report_probe.F90)
    target_link_libraries_Fortran(test.run_report PRIVATE core relatom_base)
    add_test(NAME run_report_template COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_CURRENT_SOURCE_DIR}/check_run_report.py" $<TARGET_FILE:test.run_report>)
    if(TARGET mpi_module AND MPIEXEC_EXECUTABLE)
        add_executable(test.run_report_mpi run_report_probe.F90)
        target_compile_definitions(test.run_report_mpi PRIVATE REPORT_MPI)
        target_link_libraries_Fortran(test.run_report_mpi PRIVATE mpi_module core relatom_base)
        add_test(NAME run_report_template_mpi COMMAND "${Python3_EXECUTABLE}"
            "${CMAKE_CURRENT_SOURCE_DIR}/check_run_report.py" $<TARGET_FILE:test.run_report_mpi>
            "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" 2)
        set_tests_properties(run_report_template_mpi PROPERTIES TIMEOUT 60 PROCESSORS 2)
    endif()
    if(TARGET mpi_module)
        add_test(NAME mpi_progress_install COMMAND "${Python3_EXECUTABLE}"
            "${CMAKE_CURRENT_SOURCE_DIR}/test_mpi_progress_install.py" "${CMAKE_COMMAND}"
            "${PROJECT_BINARY_DIR}" "${MPI_Fortran_COMPILER}")
    endif()
    add_test(NAME transition_library_upgrade COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_CURRENT_SOURCE_DIR}/test_transition_install.py" "${CMAKE_COMMAND}" "${CMAKE_AR}"
        "${PROJECT_BINARY_DIR}" "$<TARGET_FILE:transition_common>" "$<BOOL:${GRASP_BUILD_SERIAL_APPS}>")
    find_program(GRASP_TEST_MAKE NAMES gmake make)
    if(GRASP_TEST_MAKE)
        string(JOIN " " make_lapack ${LAPACK_LINKER_FLAGS} ${LAPACK_LIBRARIES} ${BLAS_LINKER_FLAGS} ${BLAS_LIBRARIES})
        foreach(app wfn-estimator spin-angular spin-angular_mpi mcdhf mcdhf_mpi
                    ci-solver ci-solver_mpi biorthtransform biorthtransform_mpi transition transition_phase transition_mpi)
            if(TARGET ${app})
                get_target_property(app_source ${app} SOURCE_DIR)
                file(RELATIVE_PATH app_directory "${PROJECT_SOURCE_DIR}/src/apps" "${app_source}")
                add_test(NAME legacy_make_${app} COMMAND "${Python3_EXECUTABLE}"
                    "${CMAKE_CURRENT_SOURCE_DIR}/test_legacy_make.py" ${app_directory} $<TARGET_FILE_NAME:${app}> "${GRASP_TEST_MAKE}"
                    "${Fortran_MODULE_DIRECTORY_root}" "$<TARGET_FILE_DIR:relatom_base>" "$<TARGET_FILE:csf_descriptor>"
                    "${CMAKE_Fortran_COMPILER}" "${MPI_Fortran_COMPILER}" "${make_lapack}")
                set_tests_properties(legacy_make_${app} PROPERTIES PROCESSORS 4 TIMEOUT 90 SKIP_RETURN_CODE 77)
            endif()
        endforeach()
    endif()
    add_test(NAME energy_levels_file_output
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/energy-levels/regression.py"
            $<TARGET_FILE:energy-levels> "${PROJECT_SOURCE_DIR}/data")
    set_tests_properties(energy_levels_file_output PROPERTIES TIMEOUT 30)
    foreach(variant serial mpi)
        if(variant STREQUAL "mpi" AND NOT TARGET mpi_module)
            continue()
        endif()
        set(target test.isotope_cache_${variant})
        add_executable(${target} ris4/cache_io.F90
            "${PROJECT_SOURCE_DIR}/src/apps/isotope/common/open_isotope_shift_angular_cache.f90"
)
        set_fortran_module_path(${target})
        target_link_libraries_Fortran(${target} PRIVATE core relatom_base)
        add_dependencies(${target} test.isotope_stream)
        set(cache_mpi_arguments)
        if(variant STREQUAL "mpi")
            target_compile_definitions(${target} PRIVATE CACHE_MPI)
            target_link_libraries_Fortran(${target} PRIVATE mpi_module)
            target_link_libraries(${target} PRIVATE MPI::MPI_Fortran)
            add_dependencies(${target} test.isotope_cache_serial)
            set(cache_mpi_arguments "${MPIEXEC_EXECUTABLE}" $<TARGET_FILE:test.isotope_cache_serial>)
        endif()
        add_test(NAME isotope_cache_${variant} COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/ris4/check_cache_io.py
            $<TARGET_FILE:${target}> $<TARGET_FILE:test.isotope_stream> ${cache_mpi_arguments})
        set_tests_properties(isotope_cache_${variant} PROPERTIES TIMEOUT 180)
        if(variant STREQUAL "mpi")
            set_tests_properties(isotope_cache_${variant} PROPERTIES PROCESSORS 2)
        endif()
    endforeach()
    if(TARGET isotope)
        add_test(NAME isotope_cache_reuse_serial
            COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/ris4/cache_reuse.py"
                $<TARGET_FILE:isotope> "${PROJECT_SOURCE_DIR}/data")
        set_tests_properties(isotope_cache_reuse_serial PROPERTIES TIMEOUT 60)
    endif()
    add_test(NAME isotope_line_shift_mixed_mass_shift_units
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/ris4/isotope_line_shift_units.py"
            $<TARGET_FILE:isotope-line-shift>)
    set_tests_properties(isotope_line_shift_mixed_mass_shift_units PROPERTIES TIMEOUT 30 LABELS f2018_properties)

    if(TARGET radial-density)
        add_test(NAME radial_density_serial_regression
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/radial_density/regression.py
            --serial $<TARGET_FILE:radial-density> --data ${PROJECT_SOURCE_DIR}/data)
        set_tests_properties(radial_density_serial_regression PROPERTIES TIMEOUT 180)
        if(TARGET radial-density_mpi AND MPIEXEC_EXECUTABLE)
            foreach(ranks 1 2 4)
                add_test(NAME radial_density_mpi_${ranks}
                    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/radial_density/regression.py
                    --serial $<TARGET_FILE:radial-density> --mpi $<TARGET_FILE:radial-density_mpi>
                    --mpiexec ${MPIEXEC_EXECUTABLE} --numproc-flag=${MPIEXEC_NUMPROC_FLAG}
                    --ranks ${ranks} --data ${PROJECT_SOURCE_DIR}/data)
                set_tests_properties(radial_density_mpi_${ranks} PROPERTIES
                    TIMEOUT 180 PROCESSORS ${ranks})
            endforeach()
        endif()
    endif()
    if(TARGET wfn-merge)
        add_executable(test.wfn_merge_readback wfn_merge/readback.f90)
        target_link_libraries_Fortran(test.wfn_merge_readback PRIVATE core relatom_base)
        add_test(NAME wfn_merge_select COMMAND "${Python3_EXECUTABLE}"
            "${CMAKE_CURRENT_SOURCE_DIR}/wfn_merge/test_select.py"
            $<TARGET_FILE:wfn-merge> $<TARGET_FILE:test.wfn_merge_readback>)
        set_tests_properties(wfn_merge_select PROPERTIES TIMEOUT 60 LABELS "f2018_io;f2018_serial")
        add_executable(test.wfn_merge_production wfn_merge/production_probe.f90)
        target_link_libraries_Fortran(test.wfn_merge_production PRIVATE core relatom_base)
        add_test(NAME wfn_merge_projection COMMAND "${Python3_EXECUTABLE}"
            "${CMAKE_CURRENT_SOURCE_DIR}/wfn_merge/test_projection.py"
            $<TARGET_FILE:wfn-merge> $<TARGET_FILE:test.wfn_merge_production>)
        set_tests_properties(wfn_merge_projection PROPERTIES TIMEOUT 60 LABELS "f2018_io;f2018_serial"
            ENVIRONMENT "OPENBLAS_NUM_THREADS=1;OMP_NUM_THREADS=1;PYTHONDONTWRITEBYTECODE=1")
        set(wfn_reader_sources wfn_merge/reader_paths.F90
            ../src/apps/hyperfine/common/read_hyperfine_options.f90
            ../src/apps/hyperfine/common/hyperfine_radial_integral.f90)
        add_executable(test.wfn_reader ${wfn_reader_sources})
        set_fortran_module_path(test.wfn_reader)
        target_link_libraries_Fortran(test.wfn_reader PRIVATE core relatom_base)
        set(wfn_handoff_command "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/wfn_merge/test_handoff.py"
            $<TARGET_FILE:wfn-merge> $<TARGET_FILE:wavefunction-quality> $<TARGET_FILE:test.wfn_reader>)
        add_test(NAME wfn_merge_handoff COMMAND ${wfn_handoff_command})
        set(wfn_handoff_tests wfn_merge_handoff)
        if(TARGET mpi_module AND MPIEXEC_EXECUTABLE)
            add_executable(test.wfn_reader_mpi ${wfn_reader_sources})
            set_fortran_module_path(test.wfn_reader_mpi)
            target_compile_definitions(test.wfn_reader_mpi PRIVATE PROBE_MPI)
            target_link_libraries_Fortran(test.wfn_reader_mpi PRIVATE mpi_module core relatom_base)
            foreach(ranks IN ITEMS 1 2)
                add_test(NAME wfn_merge_readback_mpi_${ranks} COMMAND ${wfn_handoff_command}
                    ${ranks} "${MPIEXEC_EXECUTABLE}" ${MPIEXEC_NUMPROC_FLAG} ${ranks}
                    ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test.wfn_reader_mpi> ${MPIEXEC_POSTFLAGS})
                set_tests_properties(wfn_merge_readback_mpi_${ranks} PROPERTIES PROCESSORS ${ranks})
                list(APPEND wfn_handoff_tests wfn_merge_readback_mpi_${ranks})
            endforeach()
        endif()
        set_tests_properties(${wfn_handoff_tests} PROPERTIES TIMEOUT 90 LABELS "f2018_io"
            ENVIRONMENT "OPENBLAS_NUM_THREADS=1;OMP_NUM_THREADS=1;PYTHONDONTWRITEBYTECODE=1")
    endif()
    # Plan 0019 read-only evaluator: analytic, corrupted and read-only fixtures.
    if(TARGET wavefunction-quality)
        add_test(NAME wavefunction_quality_inspect
            COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/wavefunction_quality/test_inspect.py"
            $<TARGET_FILE:wavefunction-quality>)
        set_tests_properties(wavefunction_quality_inspect PROPERTIES TIMEOUT 120 LABELS "f2018_io;f2018_serial")
    endif()
    add_test(NAME grasp_grid_patcher
        COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_CURRENT_SOURCE_DIR}/test_patch_grasp_grid.py")
    set_tests_properties(grasp_grid_patcher PROPERTIES ENVIRONMENT "FC=${CMAKE_Fortran_COMPILER}")
    add_executable(test.angular_sparse_storage angular_sparse_storage_probe.f90)
    target_link_libraries_Fortran(test.angular_sparse_storage PRIVATE core relatom_base)
    add_executable(test.angular_sparse_c_reader angular_sparse_c_reader.c)
    add_test(NAME angular_sparse_storage COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_CURRENT_SOURCE_DIR}/test_angular_sparse_storage.py"
        $<TARGET_FILE:test.angular_sparse_storage> $<TARGET_FILE:test.angular_sparse_c_reader>)
    set_tests_properties(angular_sparse_storage PROPERTIES TIMEOUT 120
        ENVIRONMENT "TMPDIR=${PROJECT_BINARY_DIR}/test-tmp")
    file(MAKE_DIRECTORY "${PROJECT_BINARY_DIR}/test-tmp")
    add_test(NAME application_memory_analysis COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_CURRENT_SOURCE_DIR}/test_application_memory.py")
    set_tests_properties(application_memory_analysis PROPERTIES TIMEOUT 30
        ENVIRONMENT "TMPDIR=${PROJECT_BINARY_DIR}/test-tmp;PYTHONDONTWRITEBYTECODE=1")
    if(TARGET test.biorthogonal_budget_mpi AND TARGET test.isotope_direct_rows)
        add_test(NAME application_budgets_mpi COMMAND "${Python3_EXECUTABLE}"
            "${CMAKE_CURRENT_SOURCE_DIR}/test_application_budgets.py"
            $<TARGET_FILE:test.biorthogonal_budget_mpi> $<TARGET_FILE:test.isotope_direct_rows>
            "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}")
        set_tests_properties(application_budgets_mpi PROPERTIES PROCESSORS 4 TIMEOUT 120
            ENVIRONMENT "TMPDIR=${PROJECT_BINARY_DIR}/test-tmp" LABELS "f2018_unit;f2018_mpi")
    endif()
    if(TARGET rangular_support)
        add_executable(test.potential_index potential_index_probe.f90)
        target_link_libraries_Fortran(test.potential_index PRIVATE rmcdhf_common_observed core_observed relatom_base)
        add_test(NAME potential_group_index COMMAND test.potential_index)
        set_tests_properties(potential_group_index PROPERTIES TIMEOUT 30)
        add_executable(test.windowed_csc rangular/windowed_csc_probe.f90)
        target_link_libraries_Fortran(test.windowed_csc PRIVATE rangular_diagnostics rmcdhf_common_observed core_observed relatom_base)
        add_executable(test.window_reuse rangular/window_reuse_probe.f90)
        target_link_libraries_Fortran(test.window_reuse PRIVATE rangular_diagnostics core_observed relatom_base)
        add_test(NAME windowed_csc_reuse COMMAND "${Python3_EXECUTABLE}"
            "${CMAKE_CURRENT_SOURCE_DIR}/test_window_reuse.py" $<TARGET_FILE:test.window_reuse>)
        set_tests_properties(windowed_csc_reuse PROPERTIES TIMEOUT 60
            ENVIRONMENT "TMPDIR=${PROJECT_BINARY_DIR}/test-tmp;PYTHONDONTWRITEBYTECODE=1")
        add_test(NAME windowed_csc_segments COMMAND "${Python3_EXECUTABLE}"
            "${CMAKE_CURRENT_SOURCE_DIR}/test_windowed_compact.py" $<TARGET_FILE:test.windowed_csc>)
        set_tests_properties(windowed_csc_segments PROPERTIES TIMEOUT 60
            ENVIRONMENT "TMPDIR=${PROJECT_BINARY_DIR}/test-tmp;PYTHONDONTWRITEBYTECODE=1")
        add_executable(test.windowed_boundary rangular/windowed_boundary_probe.f90)
        target_link_libraries_Fortran(test.windowed_boundary PRIVATE rangular_diagnostics rmcdhf_common_observed core_observed relatom_base)
        add_test(NAME windowed_csc_boundaries COMMAND "${Python3_EXECUTABLE}"
            "${CMAKE_CURRENT_SOURCE_DIR}/test_windowed_boundaries.py" $<TARGET_FILE:test.windowed_boundary>)
        set_tests_properties(windowed_csc_boundaries PROPERTIES TIMEOUT 300
            ENVIRONMENT "TMPDIR=${PROJECT_BINARY_DIR}/test-tmp;PYTHONDONTWRITEBYTECODE=1")
        add_executable(test.solver_memory solver_memory_probe.f90)
        target_link_libraries_Fortran(test.solver_memory PRIVATE rmcdhf_common_observed core_observed relatom_base)
        add_test(NAME solver_memory COMMAND "${Python3_EXECUTABLE}"
            "${CMAKE_CURRENT_SOURCE_DIR}/test_solver_memory.py" $<TARGET_FILE:test.solver_memory>)
        set_tests_properties(solver_memory PROPERTIES TIMEOUT 30 ENVIRONMENT "TMPDIR=${PROJECT_BINARY_DIR}/test-tmp")
        if(TARGET test.mpi_memory_budget)
            add_test(NAME mpi_solver_memory COMMAND "${Python3_EXECUTABLE}"
                "${CMAKE_CURRENT_SOURCE_DIR}/test_solver_memory.py" "${MPIEXEC_EXECUTABLE}" ${MPIEXEC_NUMPROC_FLAG} 2
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test.mpi_memory_budget> ${MPIEXEC_POSTFLAGS})
            set_tests_properties(mpi_solver_memory PROPERTIES TIMEOUT 60 PROCESSORS 2
                ENVIRONMENT "TMPDIR=${PROJECT_BINARY_DIR}/test-tmp;OPENBLAS_NUM_THREADS=1;OMP_NUM_THREADS=1")
        endif()
        add_executable(test.memory_probe rangular/memory_probe.f90)
        target_link_libraries_Fortran(test.memory_probe PRIVATE rangular_diagnostics core_observed relatom_base)
        add_test(NAME memory_ledger COMMAND "${Python3_EXECUTABLE}"
            "${CMAKE_CURRENT_SOURCE_DIR}/test_memory_ledger.py"
            $<TARGET_FILE:test.memory_probe> $<TARGET_FILE:test.windowed_csc>)
        set_tests_properties(memory_ledger PROPERTIES TIMEOUT 60
            ENVIRONMENT "TMPDIR=${PROJECT_BINARY_DIR}/test-tmp;PYTHONDONTWRITEBYTECODE=1")
        add_test(NAME memory_budget COMMAND "${Python3_EXECUTABLE}"
            "${CMAKE_CURRENT_SOURCE_DIR}/rangular/test_memory_budget.py" $<TARGET_FILE:test.memory_probe>)
        set_tests_properties(memory_budget PROPERTIES TIMEOUT 30 ENVIRONMENT "TMPDIR=${PROJECT_BINARY_DIR}")
        add_executable(test.angular_diagnostics rangular/angular_diagnostics_probe.f90)
        target_link_libraries_Fortran(test.angular_diagnostics PRIVATE rangular_diagnostics core_observed relatom_base)
        add_test(NAME angular_diagnostics COMMAND "${Python3_EXECUTABLE}"
            "${CMAKE_CURRENT_SOURCE_DIR}/rangular/test_angular_diagnostics.py" $<TARGET_FILE:test.angular_diagnostics>)
        set_tests_properties(angular_diagnostics PROPERTIES ENVIRONMENT "TMPDIR=${PROJECT_BINARY_DIR}/test-tmp")
    endif()
    add_executable(test.angular_io_fixture rangular/angular_io_fixture.f90)
    add_test(NAME angular_io_fixture COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_CURRENT_SOURCE_DIR}/rangular/test_angular_io_fixture.py"
        --fixture $<TARGET_FILE:test.angular_io_fixture>)
    set_tests_properties(angular_io_fixture PROPERTIES TIMEOUT 120)
    add_test(NAME angular_record_check COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_CURRENT_SOURCE_DIR}/test_angular_record_check.py")
    set_tests_properties(angular_record_check PROPERTIES TIMEOUT 60 SKIP_RETURN_CODE 77)
    add_test(NAME angular_baseline_capture COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_CURRENT_SOURCE_DIR}/test_angular_baseline.py")
    set_tests_properties(angular_baseline_capture PROPERTIES TIMEOUT 60 SKIP_RETURN_CODE 77)
    add_test(NAME angular_profile_analysis COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_CURRENT_SOURCE_DIR}/test_angular_profile.py")
    set_tests_properties(angular_profile_analysis PROPERTIES TIMEOUT 60)
    add_test(NAME scf_stopping_analysis COMMAND "${Python3_EXECUTABLE}" -B
        "${CMAKE_CURRENT_SOURCE_DIR}/test_compare_scf_stopping.py")
    set_tests_properties(scf_stopping_analysis PROPERTIES TIMEOUT 60
        ENVIRONMENT "TMPDIR=${PROJECT_BINARY_DIR}/test-tmp")
    add_test(NAME scf_cycle_screen COMMAND "${Python3_EXECUTABLE}" -B
        "${CMAKE_CURRENT_SOURCE_DIR}/test_scf_cycle_screen.py")
    set_tests_properties(scf_cycle_screen PROPERTIES ENVIRONMENT "TMPDIR=${PROJECT_BINARY_DIR}/test-tmp")
    add_test(NAME scf_stop_screen COMMAND "${Python3_EXECUTABLE}" -B
        "${CMAKE_CURRENT_SOURCE_DIR}/test_scf_stop_screen.py")
    add_test(NAME scf_history_analysis COMMAND "${Python3_EXECUTABLE}" -B
        "${CMAKE_CURRENT_SOURCE_DIR}/test_scf_history.py")
    set_tests_properties(scf_history_analysis PROPERTIES TIMEOUT 60 SKIP_RETURN_CODE 77
        ENVIRONMENT "TMPDIR=${PROJECT_BINARY_DIR}/test-tmp")
    add_test(NAME scf_constraint_screen_analysis COMMAND "${Python3_EXECUTABLE}" -B
        "${CMAKE_CURRENT_SOURCE_DIR}/test_scf_constraint_screen.py")
    set_tests_properties(scf_constraint_screen_analysis PROPERTIES TIMEOUT 60 SKIP_RETURN_CODE 77
        ENVIRONMENT "TMPDIR=${PROJECT_BINARY_DIR}/test-tmp")
    add_test(NAME scf_constraint_history_analysis COMMAND "${Python3_EXECUTABLE}" -B
        "${CMAKE_CURRENT_SOURCE_DIR}/test_scf_constraint_history.py")
    set_tests_properties(scf_constraint_history_analysis PROPERTIES TIMEOUT 60 SKIP_RETURN_CODE 77
        ENVIRONMENT "TMPDIR=${PROJECT_BINARY_DIR}/test-tmp")
    add_test(NAME scf_causal_drift_analysis COMMAND "${Python3_EXECUTABLE}" -B
        "${CMAKE_CURRENT_SOURCE_DIR}/test_scf_causal_drift.py")
    set_tests_properties(scf_causal_drift_analysis PROPERTIES TIMEOUT 60 SKIP_RETURN_CODE 77
        ENVIRONMENT "TMPDIR=${PROJECT_BINARY_DIR}/test-tmp")
    add_test(NAME scf_replay_analysis COMMAND "${Python3_EXECUTABLE}" -B
        "${CMAKE_CURRENT_SOURCE_DIR}/test_scf_replay.py")
    set_tests_properties(scf_replay_analysis PROPERTIES TIMEOUT 60 SKIP_RETURN_CODE 77
        ENVIRONMENT "TMPDIR=${PROJECT_BINARY_DIR}/test-tmp")
    add_test(NAME mcp_compare
        COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_CURRENT_SOURCE_DIR}/test_mcp_compare.py")
    set_tests_properties(mcp_compare PROPERTIES TIMEOUT 120 SKIP_RETURN_CODE 77)
    if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
        set_tests_properties(mcp_compare PROPERTIES ENVIRONMENT "FC=${CMAKE_Fortran_COMPILER}")
    else()
        # Only gfortran provides the chained subrecord fixture flag.
        set_tests_properties(mcp_compare PROPERTIES ENVIRONMENT "FC=gfortran")
    endif()
    add_test(NAME mcdhf_mpi_sampler
        COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_CURRENT_SOURCE_DIR}/test_sample_rmcdhf_mpi.py")
    set_tests_properties(mcdhf_mpi_sampler PROPERTIES TIMEOUT 30)
    add_test(NAME mcdhf_mpi_io_correlation COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_CURRENT_SOURCE_DIR}/test_correlate_rmcdhf_io.py")
    if(TARGET wfn-estimator AND TARGET spin-angular AND TARGET ci-solver AND TARGET gj)
        add_test(NAME descriptor_v3_calculations_serial COMMAND "${Python3_EXECUTABLE}"
            "${CMAKE_CURRENT_SOURCE_DIR}/test_v3_calculation_boundaries.py" $<TARGET_FILE_DIR:spin-angular>)
        if(TARGET spin-angular_mpi AND TARGET ci-solver_mpi AND TARGET gj_mpi AND MPIEXEC_EXECUTABLE)
            add_test(NAME descriptor_v3_calculations_mpi COMMAND "${Python3_EXECUTABLE}"
                "${CMAKE_CURRENT_SOURCE_DIR}/test_v3_calculation_boundaries.py" $<TARGET_FILE_DIR:spin-angular>
                --mpiexec "${MPIEXEC_EXECUTABLE}")
            set_tests_properties(descriptor_v3_calculations_mpi PROPERTIES PROCESSORS 2 TIMEOUT 180)
        endif()
    endif()
    if(TARGET wfn-estimator AND TARGET spin-angular AND TARGET mcdhf)
        add_executable(test.angular_cache angular_cache_probe.F90)
        target_link_libraries_Fortran(test.angular_cache PRIVATE rmcdhf_common_observed core_observed relatom_base)
        if(CMAKE_SYSTEM_NAME MATCHES "^(Linux|Darwin)$" AND CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
            target_sources(test.angular_cache PRIVATE angular_cache_allocation.c)
            target_compile_definitions(test.angular_cache PRIVATE CACHE_WRAP_MALLOC)
            if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
                target_link_options(test.angular_cache PRIVATE "LINKER:--wrap=malloc")
            endif()
        endif()
        add_test(NAME contraction_budget COMMAND "${Python3_EXECUTABLE}"
            "${CMAKE_CURRENT_SOURCE_DIR}/test_contraction_budget.py" $<TARGET_FILE:test.angular_cache>)
        set_tests_properties(contraction_budget PROPERTIES TIMEOUT 60 ENVIRONMENT "TMPDIR=${PROJECT_BINARY_DIR}/test-tmp")
        add_test(NAME windowed_csc_serial COMMAND "${Python3_EXECUTABLE}"
            "${CMAKE_CURRENT_SOURCE_DIR}/test_windowed_csc.py" $<TARGET_FILE_DIR:mcdhf>)
        add_test(NAME windowed_csc_reference_serial COMMAND "${Python3_EXECUTABLE}"
            "${CMAKE_CURRENT_SOURCE_DIR}/windowed_reference.py" $<TARGET_FILE_DIR:mcdhf>)
        set_tests_properties(windowed_csc_serial windowed_csc_reference_serial PROPERTIES TIMEOUT 180
            ENVIRONMENT "TMPDIR=${PROJECT_BINARY_DIR}/test-tmp;PYTHONDONTWRITEBYTECODE=1")
        add_test(NAME serial_mcp_identity COMMAND "${Python3_EXECUTABLE}"
            "${CMAKE_CURRENT_SOURCE_DIR}/test_serial_mcp_identity.py" $<TARGET_FILE_DIR:mcdhf> --probe $<TARGET_FILE:test.angular_cache>)
    endif()
    if(TARGET wfn-estimator AND TARGET spin-angular AND TARGET mcdhf AND TARGET ci-solver)
        add_test(NAME state_workflow_serial COMMAND "${Python3_EXECUTABLE}"
            "${CMAKE_CURRENT_SOURCE_DIR}/test_state_workflow.py" $<TARGET_FILE_DIR:wfn-estimator>)
        if(TARGET spin-angular_mpi AND TARGET mcdhf_mpi AND TARGET ci-solver_mpi AND MPIEXEC_EXECUTABLE)
            add_test(NAME state_workflow_mpi COMMAND "${Python3_EXECUTABLE}"
                "${CMAKE_CURRENT_SOURCE_DIR}/test_state_workflow.py" $<TARGET_FILE_DIR:wfn-estimator>
                --mpiexec "${MPIEXEC_EXECUTABLE}")
            set_tests_properties(state_workflow_mpi PROPERTIES PROCESSORS 2)
        endif()
    endif()
    if(TARGET wfn-estimator AND TARGET spin-angular_mpi AND TARGET mcdhf_mpi AND MPIEXEC_EXECUTABLE)
        add_test(NAME windowed_csc_mpi COMMAND "${Python3_EXECUTABLE}"
            "${CMAKE_CURRENT_SOURCE_DIR}/test_windowed_csc.py" $<TARGET_FILE_DIR:mcdhf_mpi>
            --mpiexec "${MPIEXEC_EXECUTABLE}")
        set_tests_properties(windowed_csc_mpi PROPERTIES PROCESSORS 2 TIMEOUT 180
            ENVIRONMENT "TMPDIR=${PROJECT_BINARY_DIR}/test-tmp;PYTHONDONTWRITEBYTECODE=1")
        foreach(ranks IN ITEMS 1 2 4)
            add_test(NAME windowed_csc_reference_mpi_${ranks} COMMAND "${Python3_EXECUTABLE}"
                "${CMAKE_CURRENT_SOURCE_DIR}/windowed_reference.py" $<TARGET_FILE_DIR:mcdhf_mpi>
                --mpiexec "${MPIEXEC_EXECUTABLE}" --ranks ${ranks})
            set_tests_properties(windowed_csc_reference_mpi_${ranks} PROPERTIES PROCESSORS ${ranks} TIMEOUT 180
                LABELS "f2018_io;f2018_mpi"
                ENVIRONMENT "TMPDIR=${PROJECT_BINARY_DIR}/test-tmp;PYTHONDONTWRITEBYTECODE=1")
        endforeach()
        add_test(NAME mcdhf_mcp_paths COMMAND "${Python3_EXECUTABLE}"
            "${CMAKE_CURRENT_SOURCE_DIR}/test_rmcdhf_mcp_paths.py" $<TARGET_FILE_DIR:wfn-estimator>
            --mpiexec "${MPIEXEC_EXECUTABLE}")
        set_tests_properties(mcdhf_mcp_paths PROPERTIES PROCESSORS 2 TIMEOUT 180)
    endif()
    if(TARGET rci_common)
        add_executable(test.ci_row_contract plan0038/ci_row_contract.f90 $<TARGET_OBJECTS:rci_breit_collector>)
        target_link_libraries_Fortran(test.ci_row_contract PRIVATE rci_common spin_angular breit_angular_support core relatom_base)
        add_test(NAME ci_row_contract COMMAND test.ci_row_contract)
        add_test(NAME ci_diagonal_missing COMMAND test.ci_row_contract missing)
        add_test(NAME ci_diagonal_duplicate COMMAND test.ci_row_contract duplicate)
        set_tests_properties(ci_diagonal_missing PROPERTIES PASS_REGULAR_EXPRESSION "Missing CI diagonal")
        set_tests_properties(ci_diagonal_duplicate PROPERTIES PASS_REGULAR_EXPRESSION "Repeated CI diagonal")
        add_executable(test.ci_counts plan0038/ci_counts.f90)
        target_link_libraries_Fortran(test.ci_counts PRIVATE rci_common core relatom_base)
        add_test(NAME ci_counts COMMAND test.ci_counts)
        add_test(NAME ci_counts_overflow COMMAND test.ci_counts overflow)
        set_tests_properties(ci_counts_overflow PROPERTIES PASS_REGULAR_EXPRESSION "Invalid or overflowing CI count")
    endif()
    if(TARGET ci-solver_mpi AND MPIEXEC_EXECUTABLE)
        add_executable(test.ci_counts_mpi plan0038/ci_counts_mpi.f90
            "${PROJECT_SOURCE_DIR}/src/apps/ci-solver/mpi/assemble_ci_matrix_from_restart.f90")
        set_property(TARGET test.ci_counts_mpi PROPERTY Fortran_MODULE_DIRECTORY
            "${Fortran_MODULE_DIRECTORY_root}/test.ci_counts_mpi")
        target_link_libraries_Fortran(test.ci_counts_mpi PRIVATE rci_common mpi_module core relatom_base)
        add_test(NAME ci_counts_mpi COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2
            ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test.ci_counts_mpi> ${MPIEXEC_POSTFLAGS})
        set_tests_properties(ci_counts_mpi PROPERTIES TIMEOUT 30 PROCESSORS 2 LABELS "f2018_mpi")
    endif()
    add_executable(test.angular_screening plan0038/screening_probe.f90)
    target_link_libraries_Fortran(test.angular_screening PRIVATE relatom_base)
    add_test(NAME angular_screening COMMAND test.angular_screening Final)
    foreach(fault IN ITEMS nan keep_nan infinity negative diagonal)
        add_test(NAME angular_screening_${fault} COMMAND test.angular_screening Final ${fault})
        set_tests_properties(angular_screening_${fault} PROPERTIES PASS_REGULAR_EXPRESSION "Nonfinite contribution")
    endforeach()
    if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU" AND UNIX)
        add_test(NAME angular_screening_variants COMMAND "${Python3_EXECUTABLE}"
            "${CMAKE_CURRENT_SOURCE_DIR}/plan0038/check_variants.py" "${CMAKE_Fortran_COMPILER}"
            "${Fortran_MODULE_DIRECTORY_root}/relatom_base" $<TARGET_FILE:relatom_base>)
        set_tests_properties(angular_screening_variants PROPERTIES TIMEOUT 60
            ENVIRONMENT "TMPDIR=${PROJECT_BINARY_DIR}/test-tmp;PYTHONDONTWRITEBYTECODE=1")
    endif()
    if(TARGET spin-angular)
        add_test(NAME angular_screening_ni COMMAND "${Python3_EXECUTABLE}"
            "${CMAKE_CURRENT_SOURCE_DIR}/plan0038/check_final.py" $<TARGET_FILE:spin-angular>)
        set_tests_properties(angular_screening_ni PROPERTIES TIMEOUT 120
            ENVIRONMENT "TMPDIR=${PROJECT_BINARY_DIR}/test-tmp;PYTHONDONTWRITEBYTECODE=1")
    endif()
    add_test(NAME ci_capacity COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/test_ci_capacity.py")
    set_tests_properties(ci_capacity PROPERTIES SKIP_RETURN_CODE 77
        ENVIRONMENT "TMPDIR=${PROJECT_BINARY_DIR}/test-tmp;PYTHONDONTWRITEBYTECODE=1")
    add_test(NAME ci_compare_runs COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_CURRENT_SOURCE_DIR}/test_compare_rci_runs.py")
    set_tests_properties(ci_compare_runs PROPERTIES SKIP_RETURN_CODE 77
        ENVIRONMENT "TMPDIR=${PROJECT_BINARY_DIR}/test-tmp;PYTHONDONTWRITEBYTECODE=1")
    if(TARGET wfn-estimator AND TARGET ci-solver)
        add_test(NAME ci-solver_restart_serial COMMAND "${Python3_EXECUTABLE}"
            "${CMAKE_CURRENT_SOURCE_DIR}/test_rci_restart.py"
            --rwfnestimate $<TARGET_FILE:wfn-estimator> --rci $<TARGET_FILE:ci-solver>)
        set_tests_properties(ci-solver_restart_serial PROPERTIES TIMEOUT 120 LABELS "f2018_io;f2018_serial")
    endif()
    if(TARGET wfn-estimator AND TARGET ci-solver_mpi AND MPIEXEC_EXECUTABLE)
        foreach(ranks IN ITEMS 1 2 4)
            add_test(NAME ci-solver_restart_mpi_${ranks} COMMAND "${Python3_EXECUTABLE}"
                "${CMAKE_CURRENT_SOURCE_DIR}/test_rci_restart.py"
                --rwfnestimate $<TARGET_FILE:wfn-estimator> --rci $<TARGET_FILE:ci-solver_mpi>
                --mpiexec "${MPIEXEC_EXECUTABLE}" --numproc-flag=${MPIEXEC_NUMPROC_FLAG} --ranks ${ranks})
            set_tests_properties(ci-solver_restart_mpi_${ranks} PROPERTIES TIMEOUT 240 PROCESSORS ${ranks}
                LABELS "f2018_io;f2018_mpi")
        endforeach()
    endif()
    if(UNIX AND TARGET spin-angular AND TARGET spin-angular_mpi AND TARGET ci-solver AND
       TARGET ci-solver_mpi AND MPIEXEC_EXECUTABLE)
        add_test(NAME cross_basis_interrupted_retry
            COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/test_cross_basis_retry.py"
            $<TARGET_FILE_DIR:ci-solver> --mpiexec "${MPIEXEC_EXECUTABLE}" --numproc-flag=${MPIEXEC_NUMPROC_FLAG})
        set_tests_properties(cross_basis_interrupted_retry PROPERTIES TIMEOUT 240 PROCESSORS 2 LABELS "f2018_io;f2018_mpi")
    endif()
    if(TARGET ci-solver AND TARGET ci-solver_mpi AND TARGET wfn-estimator AND MPIEXEC_EXECUTABLE)
        add_test(NAME ci-solver_matrix_reuse
            COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/test_rci_matrix_reuse.py"
            $<TARGET_FILE_DIR:ci-solver> --mpiexec "${MPIEXEC_EXECUTABLE}" --numproc-flag=${MPIEXEC_NUMPROC_FLAG})
        set_tests_properties(ci-solver_matrix_reuse PROPERTIES TIMEOUT 240 PROCESSORS 4 LABELS "f2018_io;f2018_mpi")
    endif()
    if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU" AND TARGET angular_runtime)
        add_test(NAME angular_producer_interfaces COMMAND "${Python3_EXECUTABLE}"
            "${CMAKE_CURRENT_SOURCE_DIR}/rangular/test_producer_interfaces.py" "${PROJECT_BINARY_DIR}")
    endif()
    foreach(producer IN ITEMS spin-angular spin-angular_mpi)
        if(NOT TARGET ${producer}_diag)
            continue()
        endif()
        set(binding_args)
        if(CMAKE_NM)
            list(APPEND binding_args --nm "${CMAKE_NM}")
        endif()
        if(producer STREQUAL "spin-angular_mpi")
            if(NOT MPIEXEC_EXECUTABLE)
                continue()
            endif()
            list(APPEND binding_args --mpiexec "${MPIEXEC_EXECUTABLE}" --flag=${MPIEXEC_NUMPROC_FLAG})
        endif()
        add_test(NAME ${producer}_separation COMMAND "${Python3_EXECUTABLE}"
            "${CMAKE_CURRENT_SOURCE_DIR}/rangular/test_separation.py"
            --program $<TARGET_FILE:${producer}> --diagnostic $<TARGET_FILE:${producer}_diag> ${binding_args})
        set_tests_properties(${producer}_separation PROPERTIES PROCESSORS 2 TIMEOUT 180
            ENVIRONMENT "TMPDIR=${PROJECT_BINARY_DIR}/test-tmp;RCSFS_TEST_CLI=${RCSFS_TEST_CLI}")
    endforeach()
    if(TARGET spin-angular AND NOT (TARGET spin-angular_mpi AND MPIEXEC_EXECUTABLE))
        foreach(kind IN ITEMS records lbl)
            add_test(NAME spin-angular_presort_${kind}_serial
                COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/rangular/test_presort_${kind}.py"
                --serial $<TARGET_FILE:spin-angular_diag>)
            set_tests_properties(spin-angular_presort_${kind}_serial PROPERTIES
                TIMEOUT 180 SKIP_RETURN_CODE 77 LABELS "f2018_io;f2018_serial")
        endforeach()
    endif()
    if(TARGET spin-angular_mpi AND MPIEXEC_EXECUTABLE)
        add_test(NAME spin-angular_mpi_descriptors
            COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/rangular/test_mpi_descriptors.py"
            --rangular $<TARGET_FILE:spin-angular_mpi> --diagnostic $<TARGET_FILE:spin-angular_mpi_diag>
            --rci $<TARGET_FILE:ci-solver_mpi>
            --mpiexec "${MPIEXEC_EXECUTABLE}"
            --numproc-flag=${MPIEXEC_NUMPROC_FLAG})
        set_tests_properties(spin-angular_mpi_descriptors PROPERTIES TIMEOUT 180 PROCESSORS 4
            LABELS "f2018_io;f2018_mpi")
        if(TARGET spin-angular)
            if(TARGET mcdhf AND TARGET mcdhf_mpi AND TARGET wfn-estimator)
                add_test(NAME spin-angular_lbl_reuse
                    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/rangular/test_lbl_angular.py"
                    $<TARGET_FILE_DIR:spin-angular> --mpiexec "${MPIEXEC_EXECUTABLE}" --numproc-flag=${MPIEXEC_NUMPROC_FLAG})
                set_tests_properties(spin-angular_lbl_reuse PROPERTIES TIMEOUT 420 PROCESSORS 4 LABELS "f2018_io;f2018_mpi")
            endif()
            add_test(NAME spin-angular_pair_coefficients
                COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/rangular/test_pair_coefficients.py"
                --serial $<TARGET_FILE:spin-angular> --mpi $<TARGET_FILE:spin-angular_mpi>
                --mpiexec "${MPIEXEC_EXECUTABLE}" --numproc-flag=${MPIEXEC_NUMPROC_FLAG})
            set_tests_properties(spin-angular_pair_coefficients PROPERTIES TIMEOUT 180 PROCESSORS 4
                LABELS "f2018_io;f2018_mpi")
            add_test(NAME spin-angular_presort_records
                COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/rangular/test_presort_records.py"
                --serial $<TARGET_FILE:spin-angular_diag> --mpi $<TARGET_FILE:spin-angular_mpi_diag>
                --mpiexec "${MPIEXEC_EXECUTABLE}" --numproc-flag=${MPIEXEC_NUMPROC_FLAG})
            set_tests_properties(spin-angular_presort_records PROPERTIES TIMEOUT 180 PROCESSORS 4
                LABELS "f2018_io;f2018_mpi")
            add_test(NAME spin-angular_presort_lbl
                COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/rangular/test_presort_lbl.py"
                --serial $<TARGET_FILE:spin-angular_diag> --mpi $<TARGET_FILE:spin-angular_mpi_diag>
                --mpiexec "${MPIEXEC_EXECUTABLE}" --numproc-flag=${MPIEXEC_NUMPROC_FLAG})
            set_tests_properties(spin-angular_presort_lbl PROPERTIES TIMEOUT 240 PROCESSORS 4
                SKIP_RETURN_CODE 77 LABELS "f2018_io;f2018_mpi")
        endif()
    endif()
    if(TARGET ci-solver_mpi AND MPIEXEC_EXECUTABLE)
        add_test(NAME ci-solver_mpi_breit
            COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/rci_breit.py"
            --rci $<TARGET_FILE:ci-solver_mpi> --mpiexec "${MPIEXEC_EXECUTABLE}"
            --numproc-flag=${MPIEXEC_NUMPROC_FLAG})
        set_tests_properties(ci-solver_mpi_breit PROPERTIES TIMEOUT 120 PROCESSORS 2
            LABELS "f2018_mpi")
    endif()
    if(TARGET csf_descriptor_verify)
        add_test(NAME csf_descriptor_input
            COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/test_csf_descriptors.py"
            --rangular $<TARGET_FILE:spin-angular> --diagnostic $<TARGET_FILE:spin-angular_diag> --verifier $<TARGET_FILE:csf_descriptor_verify>)
        set_tests_properties(csf_descriptor_input PROPERTIES TIMEOUT 180
            LABELS "f2018_io;f2018_serial"
            ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
        add_test(NAME spin-angular_version_comparison
            COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/test_compare_rangular_versions.py"
            --rangular $<TARGET_FILE:spin-angular> --verifier $<TARGET_FILE:csf_descriptor_verify>)
        set_tests_properties(spin-angular_version_comparison PROPERTIES TIMEOUT 180
            LABELS "f2018_io;f2018_properties;f2018_serial"
            ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
        add_test(NAME spin-angular_reuse
            COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/rangular/test_reuse.py"
            --rangular $<TARGET_FILE:spin-angular_diag> --verifier $<TARGET_FILE:csf_descriptor_verify>)
        set_tests_properties(spin-angular_reuse PROPERTIES TIMEOUT 180
            LABELS "f2018_io;f2018_serial"
            ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
    endif()
endif()

add_subdirectory(jj2lsj)
add_subdirectory(standard_grasp)
add_subdirectory(rwfnestimate)
if(Python3_Interpreter_FOUND)
    add_test(NAME binary_stream_writer COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/check_binary_stream.py"
        $<TARGET_FILE:test.binary_writer> $<TARGET_FILE:test.binary_reader>)
endif()

add_subdirectory(f2018)

if(TARGET csf_descriptor_verify AND Python3_Interpreter_FOUND)
    add_test(NAME native_descriptor_integration COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/test_native_descriptors.py --bin $<TARGET_FILE_DIR:spin-angular>)
endif()

foreach(variant mcdhf mcdhf_mpi)
    if(TARGET ${variant})
        get_target_property(app ${variant} SOURCE_DIR)
        set(target test.descriptor_input_${variant})
        set(mpi_arguments)
        if(variant MATCHES "_mpi$")
            set(loader load_csf_basis_data_mpi)
            set(angular spin-angular_mpi)
        else()
            set(loader load_csf_basis_data)
            set(angular spin-angular)
        endif()
        add_executable(${target} descriptor_rmcdhf.F90 "${app}/${loader}.f90"
            "${app}/connect_mcp_files.f90")
        set_fortran_module_path(${target})
        target_link_libraries_Fortran(${target} PRIVATE core relatom_base)
        if(variant MATCHES "_mpi$")
            target_compile_definitions(${target} PRIVATE DESCRIPTOR_MPI)
            target_link_libraries_Fortran(${target} PRIVATE mpi_module)
            set(mpi_arguments --mpiexec "${MPIEXEC_EXECUTABLE}")
        endif()
        if(NOT variant MATCHES "_mpi$")
            target_sources(${target} PRIVATE "${app}/serial_mpi_context.f90")
        endif()
        add_test(NAME descriptor_input_${variant} COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/test_rmcdhf_descriptors.py
            --angular $<TARGET_FILE:${angular}> --loader $<TARGET_FILE:${target}> ${mpi_arguments})
        set_tests_properties(descriptor_input_${variant} PROPERTIES TIMEOUT 180)
    endif()
endforeach()

add_executable(test.descriptor_lifecycle descriptor_lifecycle.f90)
target_link_libraries_Fortran(test.descriptor_lifecycle PRIVATE core relatom_base)

if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    # Also check the production merge source under the F2018 line limit in Release builds.
    file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/descriptor-merge-syntax")
    add_test(NAME descriptor_merge_f2018 COMMAND "${CMAKE_Fortran_COMPILER}"
        -std=f2018 -ffree-line-length-132 -Werror=line-truncation -fsyntax-only
        -I$<TARGET_PROPERTY:relatom_base,Fortran_MODULE_DIRECTORY>
        "${PROJECT_SOURCE_DIR}/src/lib/core/csf_basis_merging.f90")
    set_tests_properties(descriptor_merge_f2018 PROPERTIES WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/descriptor-merge-syntax")
endif()

if(Python3_Interpreter_FOUND)
    if(TARGET gj AND TARGET ci-solver)
        add_test(NAME lande_factors_serial COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/test_lande_factors.py --gj $<TARGET_FILE:gj> --rci $<TARGET_FILE:ci-solver>)
        set_tests_properties(lande_factors_serial PROPERTIES TIMEOUT 180)
    endif()
    if(TARGET gj_mpi AND TARGET ci-solver_mpi AND MPIEXEC_EXECUTABLE)
        add_test(NAME lande_factors_mpi COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/test_lande_factors.py --gj $<TARGET_FILE:gj_mpi> --rci $<TARGET_FILE:ci-solver_mpi>
            --mpiexec "${MPIEXEC_EXECUTABLE}")
        set_tests_properties(lande_factors_mpi PROPERTIES TIMEOUT 180 PROCESSORS 2)
    endif()
    if(TARGET isotope AND TARGET ci-solver AND TARGET isotope-line-shift)
        add_test(NAME isotope_shifts_serial COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/test_isotope_shifts.py --ris $<TARGET_FILE:isotope> --rci $<TARGET_FILE:ci-solver>
            --line-shift $<TARGET_FILE:isotope-line-shift>)
        set_tests_properties(isotope_shifts_serial PROPERTIES TIMEOUT 180)
    endif()
    if(TARGET isotope_mpi AND TARGET ci-solver_mpi AND TARGET isotope-line-shift AND MPIEXEC_EXECUTABLE)
        add_test(NAME isotope_shifts_mpi COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/test_isotope_shifts.py --ris $<TARGET_FILE:isotope_mpi> --rci $<TARGET_FILE:ci-solver_mpi>
            --line-shift $<TARGET_FILE:isotope-line-shift> --mpiexec "${MPIEXEC_EXECUTABLE}")
        set_tests_properties(isotope_shifts_mpi PROPERTIES TIMEOUT 180 PROCESSORS 2)
    endif()
    if(TARGET hyperfine AND TARGET ci-solver)
        add_test(NAME hyperfine_constants_serial COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/test_hyperfine_constants.py --rhfs $<TARGET_FILE:hyperfine> --rci $<TARGET_FILE:ci-solver>)
        set_tests_properties(hyperfine_constants_serial PROPERTIES TIMEOUT 180)
    endif()
    if(TARGET hyperfine_mpi AND TARGET ci-solver_mpi AND MPIEXEC_EXECUTABLE)
        add_test(NAME hyperfine_constants_mpi COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/test_hyperfine_constants.py --rhfs $<TARGET_FILE:hyperfine_mpi> --rci $<TARGET_FILE:ci-solver_mpi>
            --mpiexec "${MPIEXEC_EXECUTABLE}")
        set_tests_properties(hyperfine_constants_mpi PROPERTIES TIMEOUT 180 PROCESSORS 2)
    endif()
    if(TARGET biorthtransform)
        add_test(NAME biorthogonal_states_serial COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/test_biorthogonal_states.py $<TARGET_FILE:biorthtransform>
            --reader $<TARGET_FILE:test.biorthogonal_stream>)
        set_tests_properties(biorthogonal_states_serial PROPERTIES TIMEOUT 180)
    endif()
    if(TARGET biorthtransform_mpi AND MPIEXEC_EXECUTABLE)
        add_test(NAME biorthogonal_states_mpi COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/test_biorthogonal_states.py $<TARGET_FILE:biorthtransform_mpi>
            --reader $<TARGET_FILE:test.biorthogonal_stream>
            --mpiexec "${MPIEXEC_EXECUTABLE}")
        set_tests_properties(biorthogonal_states_mpi PROPERTIES TIMEOUT 180 PROCESSORS 2)
    endif()
    # Joint transition regression uses the diagnostic build for traversal counts.
    foreach(variant IN ITEMS transition transition_phase transition_mpi)
        if(TARGET ${variant} AND TARGET ${variant}_diag)
            if(variant STREQUAL "transition_mpi")
                if(NOT MPIEXEC_EXECUTABLE)
                    continue()
                endif()
                set(joint_launcher --mpiexec "${MPIEXEC_EXECUTABLE}")
            else()
                set(joint_launcher)
            endif()
            add_test(NAME ${variant}_joint COMMAND "${Python3_EXECUTABLE}"
                "${CMAKE_CURRENT_SOURCE_DIR}/test_transition_joint.py" "$<TARGET_FILE:${variant}>" ${joint_launcher})
            set_tests_properties(${variant}_joint PROPERTIES TIMEOUT 120)
        endif()
    endforeach()
    if(TEST transition_mpi_joint)
        set_tests_properties(transition_mpi_joint PROPERTIES PROCESSORS 2 LABELS "f2018_mpi")
    endif()
    if(TARGET biorthtransform AND TARGET transition AND TARGET transition_phase)
        add_test(NAME transition_cache_serial COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/test_transition_cache.py $<TARGET_FILE:transition>
            --reader $<TARGET_FILE:test.angular_stream>)
        set_tests_properties(transition_cache_serial PROPERTIES TIMEOUT 180)
        add_test(NAME radiative_transitions_serial COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/test_radiative_transitions.py $<TARGET_FILE:transition>
            --reader $<TARGET_FILE:test.angular_stream>)
        add_test(NAME radiative_transitions_phase COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/test_radiative_transitions.py $<TARGET_FILE:transition_phase>
            --reader $<TARGET_FILE:test.angular_stream>)
        set_tests_properties(radiative_transitions_serial radiative_transitions_phase PROPERTIES TIMEOUT 180)
    endif()
    if(TARGET biorthtransform_mpi AND TARGET transition_mpi AND MPIEXEC_EXECUTABLE)
        if(CMAKE_SYSTEM_NAME STREQUAL "Linux" AND CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
            # Exercise the real entry point with a rank-local limit on the application writer only.
            get_target_property(transition_sources transition_mpi SOURCES)
            get_target_property(transition_directory transition_mpi SOURCE_DIR)
            get_target_property(transition_libraries transition_mpi LINK_LIBRARIES)
            list(TRANSFORM transition_sources PREPEND "${transition_directory}/")
            add_executable(test.transition_limited_mpi transition_writer_limit.f90 ${transition_sources})
            target_link_libraries_Fortran(test.transition_limited_mpi PRIVATE ${transition_libraries})
            target_link_options(test.transition_limited_mpi PRIVATE "LINKER:--wrap=stream_size_limit")
            add_test(NAME transition_publication_mpi COMMAND ${Python3_EXECUTABLE}
                ${CMAKE_CURRENT_SOURCE_DIR}/test_transition_cache.py $<TARGET_FILE:transition_mpi>
                --reader $<TARGET_FILE:test.angular_stream> --mpiexec "${MPIEXEC_EXECUTABLE}"
                --limited $<TARGET_FILE:test.transition_limited_mpi>)
            set_tests_properties(transition_publication_mpi PROPERTIES TIMEOUT 60 PROCESSORS 2)
        endif()
        add_test(NAME transition_cache_mpi COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/test_transition_cache.py $<TARGET_FILE:transition_mpi>
            --reader $<TARGET_FILE:test.angular_stream> --mpiexec "${MPIEXEC_EXECUTABLE}")
        set_tests_properties(transition_cache_mpi PROPERTIES TIMEOUT 180 PROCESSORS 2)
        add_test(NAME radiative_transitions_mpi COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/test_radiative_transitions.py $<TARGET_FILE:transition_mpi>
            --reader $<TARGET_FILE:test.angular_stream>
            --mpiexec "${MPIEXEC_EXECUTABLE}")
        set_tests_properties(radiative_transitions_mpi PROPERTIES TIMEOUT 180 PROCESSORS 2)
    endif()
    if(TARGET wfn-estimator AND TARGET spin-angular AND TARGET mcdhf AND TARGET transition_phase)
        if(TARGET biorthtransform AND TARGET transition)
            add_test(NAME multielectron_transition_serial COMMAND ${Python3_EXECUTABLE}
                ${CMAKE_CURRENT_SOURCE_DIR}/test_multielectron_transition.py --bin $<TARGET_FILE_DIR:transition>)
            set_tests_properties(multielectron_transition_serial PROPERTIES TIMEOUT 180)
        endif()
        if(TARGET biorthtransform_mpi AND TARGET transition_mpi AND MPIEXEC_EXECUTABLE)
            add_test(NAME multielectron_transition_mpi COMMAND ${Python3_EXECUTABLE}
                ${CMAKE_CURRENT_SOURCE_DIR}/test_multielectron_transition.py --bin $<TARGET_FILE_DIR:transition_mpi>
                --mpiexec "${MPIEXEC_EXECUTABLE}")
            set_tests_properties(multielectron_transition_mpi PROPERTIES TIMEOUT 180 PROCESSORS 2)
        endif()
    endif()
endif()

if(TARGET biorthtransform AND TARGET transition AND TARGET transition_phase AND Python3_Interpreter_FOUND)
    add_test(NAME descriptor_dual_basis_pipeline COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/test_descriptor_pipeline.py --bin $<TARGET_FILE_DIR:biorthtransform>)
    set_tests_properties(descriptor_dual_basis_pipeline PROPERTIES TIMEOUT 180)
    if(TARGET biorthtransform_mpi AND TARGET transition_mpi AND MPIEXEC_EXECUTABLE)
        add_test(NAME descriptor_dual_basis_pipeline_mpi COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/test_descriptor_pipeline.py --bin $<TARGET_FILE_DIR:biorthtransform_mpi>
            --mpiexec "${MPIEXEC_EXECUTABLE}" --ci)
        set_tests_properties(descriptor_dual_basis_pipeline_mpi PROPERTIES TIMEOUT 180 PROCESSORS 2)
    endif()
endif()
if(TARGET mpi_module)
    add_executable(test.descriptor_collectives descriptor_collectives.f90)
    target_link_libraries_Fortran(test.descriptor_collectives PRIVATE mpi_module core relatom_base)
    foreach(ranks 1 2 4)
        add_test(NAME descriptor_collectives_mpi_${ranks}
            COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${ranks}
            $<TARGET_FILE:test.descriptor_collectives> valid)
        set_tests_properties(descriptor_collectives_mpi_${ranks} PROPERTIES TIMEOUT 30 PROCESSORS ${ranks})
    endforeach()
    add_test(NAME descriptor_collectives_mpi_error
        COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2
        $<TARGET_FILE:test.descriptor_collectives> error)
    set_tests_properties(descriptor_collectives_mpi_error PROPERTIES TIMEOUT 30 PROCESSORS 2 WILL_FAIL TRUE)
endif()

foreach(variant transition transition_phase transition_mpi)
    if(TARGET ${variant})
        get_target_property(app ${variant} SOURCE_DIR)
        set(target test.descriptor_merge_${variant})
        add_executable(${target} descriptor_merge.F90)
        set_fortran_module_path(${target})
        target_link_libraries_Fortran(${target} PRIVATE transition_common core relatom_base)
        set(mpi_arguments)
        if(variant MATCHES "_mpi$")
            target_sources(${target} PRIVATE
                "${app}/merge_transition_csf_bases.f90"
                "${app}/load_initial_transition_basis.f90"
                "${app}/load_final_transition_basis.f90"
                "${app}/merge_transition_basis_records.f90")
            target_compile_definitions(${target} PRIVATE DESCRIPTOR_MPI)
            target_link_libraries_Fortran(${target} PRIVATE mpi_module)
            set(mpi_arguments --mpiexec "${MPIEXEC_EXECUTABLE}")
        else()
            target_link_libraries_Fortran(${target} PRIVATE transition_serial)
        endif()
        add_test(NAME descriptor_merge_${variant} COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/test_descriptor_merge.py $<TARGET_FILE:${target}> ${mpi_arguments})
        set_tests_properties(descriptor_merge_${variant} PROPERTIES TIMEOUT 60)
    endif()
endforeach()

set(RCSFS_TEST_CLI "$ENV{RCSFS_TEST_CLI}" CACHE FILEPATH "V3-capable rcsfs CLI used only to prepare test fixtures")
function(set_native_fixture_environment directory)
    get_property(tests DIRECTORY "${directory}" PROPERTY TESTS)
    if(tests AND RCSFS_TEST_CLI)
        set_property(TEST ${tests} DIRECTORY "${directory}" APPEND PROPERTY ENVIRONMENT "RCSFS_TEST_CLI=${RCSFS_TEST_CLI}")
    endif()
    get_property(children DIRECTORY "${directory}" PROPERTY SUBDIRECTORIES)
    foreach(child IN LISTS children)
        set_native_fixture_environment("${child}")
    endforeach()
endfunction()
set_native_fixture_environment("${CMAKE_CURRENT_SOURCE_DIR}")

foreach(app IN ITEMS biorthtransform biorthtransform_mpi)
    if(TARGET ${app})
        set(probe test.${app}_occupation)
        add_executable(${probe} biorthogonal_occupation.F90)
        set_fortran_module_path(${probe})
        target_link_libraries_Fortran(${probe} PRIVATE biorthogonal_common spin_angular core relatom_base)
        if(app STREQUAL "biorthtransform_mpi")
            target_compile_definitions(${probe} PRIVATE TEST_MPI)
            target_link_libraries_Fortran(${probe} PRIVATE mpi_module)
            if(MPIEXEC_EXECUTABLE)
                add_test(NAME biorthogonal_occupation_mpi COMMAND ${MPIEXEC_EXECUTABLE}
                    ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS} $<TARGET_FILE:${probe}> ${MPIEXEC_POSTFLAGS})
                set_tests_properties(biorthogonal_occupation_mpi PROPERTIES PROCESSORS 2 TIMEOUT 30)
            endif()
        else()
            add_test(NAME biorthogonal_occupation_serial COMMAND ${probe})
        endif()
    endif()
endforeach()
