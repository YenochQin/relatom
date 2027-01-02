# These are ordinary Fortran modules. The private runtime has no solver
# reader, trace collector, memory ledger or dependency on the diagnostic tools.
set(runtime_sources
    angular_coefficient_buffer binary_stream_channel binary_stream_writer machine_constants
    memory_budget memory_settings memory_snapshot
    angular_index angular_buffer_storage angular_term_storage angular_dataset_files angular_sparse_storage angular_window_format
    binary_stream_codec binary_stream_publish binary_stream_io binary_stream_output
    config_file config_options application_config ci_cache_io calculation_state_files csf_descriptor_c_bindings csf_descriptor_reader csf_progress
    integer_format log_factorial_table machine_limits memory_arithmetic memory_resources memory_policy_rules
    posix_services program_banners run_report run_timer terminal_output two_electron_csf_filter)
list(TRANSFORM runtime_sources PREPEND "${PROJECT_SOURCE_DIR}/src/lib/core/")
list(TRANSFORM runtime_sources APPEND ".f90")
get_target_property(kernel_sources spin_angular ANGULAR_PAIR_SOURCES)
list(TRANSFORM kernel_sources PREPEND "${PROJECT_SOURCE_DIR}/src/lib/spin_angular/")
add_library(angular_runtime STATIC
    ${runtime_sources}
    runtime/angular_reader.f90
    runtime/angular_window_storage.f90
    runtime/two_electron_output.f90
    runtime/two_electron_angular_coefficients.f90
    "${PROJECT_SOURCE_DIR}/src/lib/breit_angular_support/breit_radial_weights.f90"
    "${PROJECT_SOURCE_DIR}/src/lib/core/stream_files.c"
    ${kernel_sources}
    $<TARGET_OBJECTS:angular_primitives>
    $<TARGET_OBJECTS:spin_angular_shared>)
setup_fortran_modules(angular_runtime)
retire_fortran_modules("angular_runtime"
    angular_solver_input closed_shell_mcp mcp_coefficient_output breit_angular_coefficient_buffer)
target_include_directories(angular_runtime PUBLIC
    $<TARGET_PROPERTY:angular_primitives,Fortran_MODULE_DIRECTORY>
    $<TARGET_PROPERTY:spin_angular_shared,Fortran_MODULE_DIRECTORY>)
install(DIRECTORY "${Fortran_MODULE_DIRECTORY_root}/angular_primitives/" DESTINATION lib/angular_runtime
    FILES_MATCHING PATTERN "*.mod")
set_source_files_properties("${PROJECT_SOURCE_DIR}/src/lib/core/program_banners.f90"
    PROPERTIES COMPILE_OPTIONS "$<$<Fortran_COMPILER_ID:GNU>:-ffree-line-length-none>")
target_link_libraries_Fortran(angular_runtime PRIVATE relatom_base relatom_version)
target_link_libraries(angular_runtime PUBLIC csf_descriptor)
install(TARGETS angular_runtime DESTINATION lib/)

if(TARGET mpi_module)
    set(mpi_sources mpi_grant_layout mpi_memory_budget mpi_shared_csf_descriptors
        mpi_csf_collectives mpi_csf_storage mpi_io_errors mpi_memory_constraints mpi_memory_domain
        mpi_element_counts mpi_angular_shards mpi_state mpi_runtime mpi_run_logging
        mpi_utilities mpi_application_config mpi_work_paths mpi_change_directory
        mpi_current_directory mpi_make_directory)
    list(TRANSFORM mpi_sources PREPEND "${PROJECT_SOURCE_DIR}/src/lib/mpi/")
    list(TRANSFORM mpi_sources APPEND ".f90")
    add_library(angular_mpi_runtime STATIC ${mpi_sources})
    setup_fortran_modules(angular_mpi_runtime)
    retire_fortran_modules("angular_mpi_runtime" mpi_calculation_state mpi_mcp_calculation_input)
    # Only the Open MPI transport selection uses the platform preprocessor.
    set(mpi_bootstrap "${PROJECT_SOURCE_DIR}/src/lib/mpi/mpi_runtime.f90")
    set_source_files_properties("${mpi_bootstrap}" PROPERTIES Fortran_PREPROCESS ON)
    get_source_file_property(runtime_flags "${mpi_bootstrap}"
        DIRECTORY "${PROJECT_SOURCE_DIR}/src/lib/mpi" COMPILE_DEFINITIONS)
    if(runtime_flags)
        set_property(SOURCE "${mpi_bootstrap}" APPEND PROPERTY COMPILE_DEFINITIONS ${runtime_flags})
    endif()
    target_link_libraries_Fortran(angular_mpi_runtime PRIVATE angular_runtime relatom_base)
    target_link_libraries(angular_mpi_runtime PUBLIC MPI::MPI_Fortran)
    install(TARGETS angular_mpi_runtime DESTINATION lib/)
endif()
