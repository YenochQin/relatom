# Compile the same numerical and file-format modules with the tracing drivers.
add_library(rangular_diagnostics STATIC ${angular_common_sources}
    angular_columns.f90
    angular_window_writer.f90
    angular_output.f90
    angular_window_prefix.f90
    angular_sort_budget.f90
    angular_pair_operations.f90
    angular_lifetime.f90
    angular_block_profile.f90
    angular_reports.f90
    angular_heap.c
    angular_record_trace.f90
    rangular_profile.f90
    angular_cache_statistics.f90)
set_target_properties(rangular_diagnostics PROPERTIES Fortran_MODULE_DIRECTORY
    "${Fortran_MODULE_DIRECTORY_root}/rangular_diagnostics")
target_link_libraries_Fortran(rangular_diagnostics PRIVATE spin_angular_observed core_observed relatom_base)

function(setup_angular_tool target)
    set_target_properties(${target} PROPERTIES Fortran_MODULE_DIRECTORY "${Fortran_MODULE_DIRECTORY_root}/${target}"
        RUNTIME_OUTPUT_DIRECTORY "${CMAKE_RUNTIME_OUTPUT_DIRECTORY}/diagnostics")
    target_link_libraries_Fortran(${target} PRIVATE rangular_diagnostics spin_angular_observed ${ARGN} core_observed relatom_base)
endfunction()

if(TARGET spin-angular)
    add_executable(spin-angular_diag
        ../serial/angular_pair_cache.f90
        rangular_reuse.f90
        ../serial/rangular_input.f90
        ../serial/read_calculation_options.f90
        ../serial/write_mcp_sparsity_summary.f90
        ../serial/angular_serial_block.f90
        compute_mcp_angular_coefficients.f90
        ../serial/open_mcp_outputs.f90
        ../serial/angular_serial_run.f90
        rangular_diag_main.f90)
    setup_angular_tool(spin-angular_diag)
endif()

if(TARGET spin-angular_mpi)
    add_executable(spin-angular_mpi_diag
        ../mpi/angular_block_request.f90
        angular_sort_budget_mpi.f90
        ../mpi/angular_parent_input.f90
        ../mpi/rangular_mpi_input.f90
        ../mpi/read_calculation_options.f90
        ../mpi/write_mcp_sparsity_summary_mpi.f90
        ../mpi/open_mcp_outputs_mpi.f90
        ../mpi/angular_mpi_block.f90
        compute_mcp_angular_coefficients_mpi.f90
        ../mpi/angular_mpi_run.f90
        rangular_mpi_diag_main.f90)
    setup_angular_tool(spin-angular_mpi_diag mpi_module_observed)
endif()

if(GRASP_DIAGNOSTIC_BUILD)
    foreach(target IN ITEMS rangular_diagnostics spin-angular_diag spin-angular_mpi_diag)
        if(TARGET ${target})
            target_compile_options(${target} PRIVATE $<$<COMPILE_LANG_AND_ID:Fortran,GNU>:-Werror=unused-dummy-argument>)
        endif()
    endforeach()
endif()
