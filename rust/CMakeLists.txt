# Build the suite-owned Rust reader alongside the ordinary numerical libraries.
foreach(legacy RCSFS_DESCRIPTOR_SOURCE_DIR RCSFS_DESCRIPTOR_LIBRARY)
    if(DEFINED ${legacy} AND NOT "${${legacy}}" STREQUAL "")
        message(FATAL_ERROR
            "${legacy} is no longer supported. Remove it from the CMake cache; "
            "the suite builds rust/ into its own lib directory.")
    endif()
endforeach()
# Server tests can reuse a supplied reader archive without a Rust toolchain.
if(DEFINED RUST_READER_LIB OR DEFINED ENV{RUST_READER_LIB})
    set(RUST_READER_LIB "$ENV{RUST_READER_LIB}" CACHE FILEPATH "Prebuilt server libcsf_descriptor.a")
    if(NOT IS_READABLE "${RUST_READER_LIB}" OR IS_DIRECTORY "${RUST_READER_LIB}")
        message(FATAL_ERROR "Cannot read RUST_READER_LIB='${RUST_READER_LIB}'")
    endif()
    file(REAL_PATH "${RUST_READER_LIB}" reader_archive)
    message(STATUS "Using prebuilt CSF descriptor reader: ${reader_archive}")
else()
    option(GRASP_CSF_READER_OFFLINE "Run Cargo offline for the bundled reader" OFF)
    set(GRASP_RUST_VERSION "1.99.0" CACHE STRING "Minimum Rust release version for the bundled reader")
    if(NOT GRASP_RUST_VERSION MATCHES "^[0-9]+\\.[0-9]+\\.[0-9]+$")
        message(FATAL_ERROR "GRASP_RUST_VERSION must be a numeric major.minor.patch version")
    endif()
    find_program(GRASP_CARGO cargo REQUIRED)
    find_program(GRASP_RUSTC rustc REQUIRED)
    if(NOT UNIX)
        message(FATAL_ERROR "Native reader linking is currently validated on Unix; provide a platform linker implementation")
    endif()

    get_filename_component(build_parent "${PROJECT_BINARY_DIR}" DIRECTORY)
    set(GRASP_RUST_CACHE_DIR "${build_parent}/.relatom-rust" CACHE PATH
        "Shared Cargo target directory and validated CSF reader archives")
    if(NOT IS_ABSOLUTE "${GRASP_RUST_CACHE_DIR}")
        message(FATAL_ERROR "GRASP_RUST_CACHE_DIR must be an absolute path")
    endif()
    set(reader_archive "${CMAKE_ARCHIVE_OUTPUT_DIRECTORY}/libcsf_descriptor.a")
    set(reader_cache "${CMAKE_CURRENT_SOURCE_DIR}/reader_cache.cmake")
    set(reader_options
        "-DGRASP_RUST_CACHE_DIR=${GRASP_RUST_CACHE_DIR}"
        "-DGRASP_RUSTC=${GRASP_RUSTC}" "-DGRASP_CARGO=${GRASP_CARGO}"
        "-DGRASP_RUST_VERSION=${GRASP_RUST_VERSION}"
        "-DGRASP_CSF_READER_OFFLINE=${GRASP_CSF_READER_OFFLINE}")
    include("${reader_cache}")
    add_custom_target(csf_descriptor_build
        COMMAND "${CMAKE_COMMAND}" ${reader_options} "-Dreader_output=${reader_archive}" -P "${reader_cache}"
        BYPRODUCTS "${reader_archive}"
        VERBATIM)
endif()
add_library(csf_descriptor STATIC IMPORTED GLOBAL)
set_target_properties(csf_descriptor PROPERTIES IMPORTED_LOCATION "${reader_archive}")
if(TARGET csf_descriptor_build)
    add_dependencies(csf_descriptor csf_descriptor_build)
endif()
target_link_libraries(csf_descriptor INTERFACE ${CMAKE_DL_LIBS} m)
if(APPLE)
    # The native Rust archive uses CoreFoundation for system time-zone lookup.
    find_library(GRASP_COREFOUNDATION_FRAMEWORK CoreFoundation REQUIRED)
    target_link_libraries(csf_descriptor INTERFACE "${GRASP_COREFOUNDATION_FRAMEWORK}")
endif()

# FindThreads requires C or CXX. Test the POSIX symbol with the Fortran
# linker that will consume the Rust archive. The probe is never executed.
include(CheckSourceCompiles)
block()
    set(CMAKE_TRY_COMPILE_TARGET_TYPE EXECUTABLE)
    set(pthread_probe [=[
program check_pthread
    use, intrinsic :: iso_c_binding, only: c_int, c_ptr, c_funptr, c_null_ptr, c_null_funptr
    implicit none
    interface
        integer(c_int) function pthread_create(thread, attr, start_routine, arg) bind(C)
            import :: c_int, c_ptr, c_funptr
            type(c_ptr), value :: thread, attr, arg
            type(c_funptr), value :: start_routine
        end function pthread_create
    end interface
    print *, pthread_create(c_null_ptr, c_null_ptr, c_null_funptr, c_null_ptr)
end program check_pthread
]=])
    check_source_compiles(Fortran "${pthread_probe}" GRASP_PTHREAD_IN_LIBC)
    if(NOT GRASP_PTHREAD_IN_LIBC)
        list(APPEND CMAKE_REQUIRED_LINK_OPTIONS -pthread)
        check_source_compiles(Fortran "${pthread_probe}" GRASP_PTHREAD_WITH_FLAG)
        if(NOT GRASP_PTHREAD_WITH_FLAG)
            message(FATAL_ERROR "The Fortran linker could not resolve pthread_create, even with -pthread")
        endif()
        target_link_options(csf_descriptor INTERFACE -pthread)
    endif()
endblock()

set(reader_install_dependencies)
if(TARGET csf_descriptor_build AND CMAKE_VERSION VERSION_GREATER_EQUAL 4.5)
    set(reader_install_dependencies BUILD_DEPENDS csf_descriptor_build)
endif()
install(FILES "${reader_archive}" DESTINATION lib ${reader_install_dependencies})
install(FILES include/rcsfs_descriptor.h DESTINATION include)
install(FILES LICENSE DESTINATION share/licenses/grasp-csf-descriptor)

if(BUILD_TESTING AND TARGET csf_descriptor_build)
    get_filename_component(rustc_bin_dir "${GRASP_RUSTC}" DIRECTORY)
    find_program(GRASP_RUSTDOC rustdoc HINTS "${rustc_bin_dir}" NO_DEFAULT_PATH NO_CACHE)
    set(reader_test_environment "RUSTC=${GRASP_RUSTC}")
    if(GRASP_RUSTDOC)
        list(APPEND reader_test_environment "RUSTDOC=${GRASP_RUSTDOC}")
    endif()
    add_test(NAME csf_descriptor_rust
        COMMAND "${CMAKE_COMMAND}" -E env ${reader_test_environment} "${GRASP_CARGO}" test
            ${reader_cargo_args} --jobs 4
        WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")
    set_tests_properties(csf_descriptor_rust PROPERTIES TIMEOUT 300 PROCESSORS 4)
endif()
