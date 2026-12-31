# Retire stale experimental order selectors in existing build trees.
unset(GRASP_ANGULAR_ORDER CACHE)
set(GRASP_ANGULAR_BATCH "4096" CACHE STRING "Contributions per generation budget unit")
set(GRASP_ANGULAR_SEGMENT "65536" CACHE STRING "Contributions per ANG-CSFS segment")
foreach(setting IN ITEMS GRASP_ANGULAR_BATCH GRASP_ANGULAR_SEGMENT)
    if(NOT "${${setting}}" MATCHES "^[1-9][0-9]*$" OR ${setting} GREATER 65536)
        message(FATAL_ERROR "${setting} must be in 1..65536")
    endif()
endforeach()
configure_file(angular_staging_config.f90.in angular_staging_config.f90 @ONLY)

# The configuration contains only the two user-selected capacity constants.
set(shared_sources
    csf_block_cutoffs.f90
    angular_column_storage.f90
    angular_window_core.f90
    angular_file_output.f90
    angular_prefix_reader.f90
    angular_storage_check.f90
    angular_storage.c
    angular_sort_policy.f90
    angular_scratch.f90
    angular_emission.f90
    angular_pair_kernels.f90
    angular_pairs.f90
    angular_generation.f90
    angular_arguments.f90
    mcp_generation_options.f90
    rangular_input_summary.f90)
list(TRANSFORM shared_sources PREPEND "${CMAKE_CURRENT_SOURCE_DIR}/")
list(APPEND shared_sources "${CMAKE_CURRENT_BINARY_DIR}/angular_staging_config.f90")
add_library(rangular_support STATIC ${shared_sources}
    angular_columns.f90
    angular_window_writer.f90
    angular_output.f90
    angular_window_prefix.f90
    angular_sort_budget.f90
    angular_pair_operations.f90)
set_property(TARGET rangular_support PROPERTY ANGULAR_SHARED_SOURCES "${shared_sources}")
setup_fortran_modules(rangular_support)
target_link_libraries_Fortran(rangular_support PRIVATE angular_runtime relatom_base)
install(TARGETS rangular_support DESTINATION lib/)
retire_fortran_modules("rangular_support" angular_lifetime angular_record_trace rangular_profile angular_coefficient_channels lbl_angular_reuse locate_mcp_restart_position_interface rangular_summary_file
    angular_group_sort angular_merge_budget angular_page_pool angular_runs coefficient_staging)
