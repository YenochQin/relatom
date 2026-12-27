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
add_library(rangular_support STATIC
    csf_block_cutoffs.f90
    "${CMAKE_CURRENT_BINARY_DIR}/angular_staging_config.f90"
    angular_columns.f90
    angular_window_writer.f90
    angular_output.f90
    angular_window_prefix.f90
    angular_storage_check.f90
    angular_storage.c
    angular_sort_budget.f90
    angular_lifetime.f90
    angular_record_trace.f90
    angular_scratch.f90
    mcp_generation_options.f90
    rangular_input_summary.f90
    rangular_profile.f90
)
setup_fortran_modules(rangular_support)
target_link_libraries_Fortran(rangular_support PRIVATE core relatom_base)
install(TARGETS rangular_support DESTINATION lib/)
retire_fortran_modules("rangular_support" angular_coefficient_channels lbl_angular_reuse locate_mcp_restart_position_interface rangular_summary_file
    angular_group_sort angular_merge_budget angular_page_pool angular_runs coefficient_staging)
