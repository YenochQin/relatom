# Compile the same numerical and file-format modules with the tracing drivers.
add_library(rangular_diagnostics STATIC ${angular_common_sources}
    common/angular_columns.f90
    common/angular_window_writer.f90
    common/angular_output.f90
    common/angular_window_prefix.f90
    common/angular_sort_budget.f90
    common/angular_pair_operations.f90
    common/angular_lifetime.f90
    common/angular_block_profile.f90
    common/angular_reports.f90
    common/angular_heap.c
    common/angular_record_trace.f90
    common/rangular_profile.f90
    common/angular_cache_statistics.f90)
set_target_properties(rangular_diagnostics PROPERTIES Fortran_MODULE_DIRECTORY
    "${Fortran_MODULE_DIRECTORY_root}/rangular_diagnostics")
target_link_libraries_Fortran(rangular_diagnostics PRIVATE spin_angular_observed core_observed relatom_base)

function(setup_angular_tool target)
    set_target_properties(${target} PROPERTIES Fortran_MODULE_DIRECTORY "${Fortran_MODULE_DIRECTORY_root}/${target}"
        RUNTIME_OUTPUT_DIRECTORY "${CMAKE_RUNTIME_OUTPUT_DIRECTORY}/diagnostics")
    target_link_libraries_Fortran(${target} PRIVATE rangular_diagnostics spin_angular_observed ${ARGN} core_observed relatom_base)
endfunction()

if(TARGET spin-angular)
    get_target_property(serial_dir spin-angular SOURCE_DIR)
    add_executable(spin-angular_diag
        ${serial_dir}/angular_pair_cache.f90
        serial/rangular_reuse.f90
        ${serial_dir}/rangular_input.f90
        ${serial_dir}/read_calculation_options.f90
        ${serial_dir}/write_mcp_sparsity_summary.f90
        ${serial_dir}/angular_serial_block.f90
        serial/compute_mcp_angular_coefficients.f90
        ${serial_dir}/open_mcp_outputs.f90
        ${serial_dir}/angular_serial_run.f90
        serial/rangular_diag_main.f90)
    setup_angular_tool(spin-angular_diag)
endif()

if(TARGET spin-angular_mpi)
    get_target_property(mpi_dir spin-angular_mpi SOURCE_DIR)
    add_executable(spin-angular_mpi_diag
        ${mpi_dir}/angular_block_request.f90
        mpi/angular_sort_budget_mpi.f90
        ${mpi_dir}/angular_parent_input.f90
        ${mpi_dir}/rangular_mpi_input.f90
        ${mpi_dir}/read_calculation_options.f90
        ${mpi_dir}/write_mcp_sparsity_summary_mpi.f90
        ${mpi_dir}/open_mcp_outputs_mpi.f90
        ${mpi_dir}/angular_mpi_block.f90
        mpi/compute_mcp_angular_coefficients_mpi.f90
        ${mpi_dir}/angular_mpi_run.f90
        mpi/rangular_mpi_diag_main.f90)
    setup_angular_tool(spin-angular_mpi_diag mpi_module_observed)
endif()

if(GRASP_DIAGNOSTIC_BUILD)
    foreach(target IN ITEMS rangular_diagnostics spin-angular_diag spin-angular_mpi_diag)
        if(TARGET ${target})
            target_compile_options(${target} PRIVATE $<$<COMPILE_LANG_AND_ID:Fortran,GNU>:-Werror=unused-dummy-argument>)
        endif()
    endforeach()
endif()
