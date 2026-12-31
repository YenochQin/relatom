# To build the CMake-based bits you first need to set up the build directory
# (out of tree builds are preferred). For that run:
#
#    mkdir build/ && cd build/ && cmake ..
#
# And then build and install with
#
#    cmake --build build/ --target install
#
# which will compile and install binaries and libraries to bin/ and lib/
#

# Require the supported server baseline and its CMake policy defaults.
cmake_minimum_required(VERSION 3.31)

project(grasp LANGUAGES Fortran C)

set(default_build_testing OFF)
if(EXISTS "${PROJECT_SOURCE_DIR}/test/CMakeLists.txt")
    set(default_build_testing ON)
endif()
option(BUILD_TESTING "Build and register RelAtom development tests" ${default_build_testing})
if(BUILD_TESTING AND NOT default_build_testing)
    message(FATAL_ERROR "BUILD_TESTING=ON requires test/ from a full RelAtom source tree.")
endif()
# Regenerate the CTest entry point even when tests are disabled in an existing build.
enable_testing()

# GNU Fortran also searches beside the source file for modules. Old in-source
# .mod files can silently override a freshly built grasp_parameters/radial_grid_state capacity.
file(GLOB_RECURSE GRASP_IN_SOURCE_MODULES "${PROJECT_SOURCE_DIR}/src/*.mod" "${PROJECT_SOURCE_DIR}/src/*.smod")
if(GRASP_IN_SOURCE_MODULES)
    message(FATAL_ERROR
        "Legacy .mod files exist under src/. Move these generated files out of "
        "the source tree before configuring an out-of-source build; they can "
        "override the new radial-grid capacity.")
endif()

# "Release" will be the default build type, which gives us optimization flags etc.
# The other relevant option would be "Debug", which disables optimizations and
# enables debugging symbols. The debug build can be enabled when setting up the
# build directory with CMake:
#
#     cmake -DCMAKE_BUILD_TYPE=Debug ..
#
if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE "Release" CACHE STRING
        "Choose the type of build, options are: Release Debug."
        FORCE
    )
endif(NOT CMAKE_BUILD_TYPE)

option(GRASP_ENABLE_MPI "Build MPI-dependent libraries and programs" ON)
option(GRASP_OPENMPI_OSC_SM "Default Suite MPI programs to the Open MPI osc/sm component" OFF)
option(GRASP_JJ2LSJ_OPENMP "Enable OpenMP LS-row conversion in jj2lsj_omp" ON)
include(cmake/FortranProfiles.cmake)
include(cmake/FortranToolchain.cmake)
include(cmake/BlasLapackLP64.cmake)
if(GRASP_ENABLE_MPI)
    find_package(MPI REQUIRED COMPONENTS Fortran)
    if(NOT MPI_Fortran_HAVE_F08_MODULE)
        message(FATAL_ERROR "Suite MPI targets require mpi_f08 built for ${CMAKE_Fortran_COMPILER}. "
            "Set MPI_HOME to a compatible MPI prefix or use --no-mpi.")
    endif()
    if(NOT MPIEXEC_EXECUTABLE OR NOT MPIEXEC_NUMPROC_FLAG)
        message(FATAL_ERROR "Strict MPI validation requires an MPI launcher and rank flag")
    endif()
endif()
if(GRASP_JJ2LSJ_OPENMP)
    find_package(OpenMP REQUIRED COMPONENTS Fortran)
endif()
# A failure after compiler and library discovery should never trigger a compiler retry.
set(GRASP_COMPILER_ID "${CMAKE_Fortran_COMPILER_ID}" CACHE INTERNAL "Configured Fortran compiler family")

# We need special functions to handle linking Fortran modules between libraries
# etc. The Fortran_MODULE_DIRECTORY_root variable is the directory where all the
# .mod files get written to. It is set be the modules/ subdirectory of the build
# directory.
#
# For every library, the modules get stored in
# ${Fortran_MODULE_DIRECTORY_root}/<library_name>/ so the modules from different
# libraries are separated from each other.
#
#
# Command: setup_fortran_modules(target)
#
# Needs to be called on all libraries that provide modules. It set the
# Fortran_MODULE_DIRECTORY variable for the target, which is then used by
# target_link_libraries_Fortran to set up the appropriate include directories.
#
# Example:
#
#     setup_fortran_modules(core)
#
#
# Command: target_link_libraries_Fortran(target mode libraries...)
#
# Similar to target_link_libraries(), but will also set up paths so that the
# compiler could fine the the Fortran .mod files from of the libraries. Unlike
# for the standard command, mode ( = PUBLIC, PRIVATE) is mandatory.
#
# Modified version of: https://stackoverflow.com/a/43918277/1601695
#
# Example:
#
#     target_link_libraries_Fortran(rcsfsplit PRIVATE relatom_base core)
#
set(Fortran_MODULE_DIRECTORY_root ${CMAKE_CURRENT_BINARY_DIR}/modules)
# Retire the former interfaces when upgrading an existing build or installation.
foreach(obsolete_module IN ITEMS core/csf_byte_packing_impl.mod core/radial_node_count_impl.mod core/isotope_data_records.mod
        core/isotope_data_format.mod core/isotope_data_input.mod grasp_mpi/mpi_isotope_input.mod
        core/run_timer_start.mod core/run_timer_finish.mod breit_angular_support/breit_angular_coefficient_dispatch.mod
        isotope/vinti_radial_integral_interface.mod isotope_mpi/vinti_radial_integral_interface.mod
        rci/vinti_radial_integral_interface.mod rci_mpi/vinti_radial_integral_interface.mod)
    file(REMOVE "${Fortran_MODULE_DIRECTORY_root}/${obsolete_module}")
    install(CODE "file(REMOVE \"\$ENV{DESTDIR}\${CMAKE_INSTALL_PREFIX}/lib/${obsolete_module}\")")
endforeach()
include(cmake/RetiredFortranModules.cmake)
file(REMOVE
    "${Fortran_MODULE_DIRECTORY_root}/core/csf_byte_packing.smod"
    "${Fortran_MODULE_DIRECTORY_root}/core/csf_byte_packing@csf_byte_packing_compatibility.smod"
    "${Fortran_MODULE_DIRECTORY_root}/core/radial_node_count.smod"
    "${Fortran_MODULE_DIRECTORY_root}/core/radial_node_count@radial_node_count_compatibility.smod"
    "${Fortran_MODULE_DIRECTORY_root}/rci/dspevx_interface.mod"
    "${Fortran_MODULE_DIRECTORY_root}/rci_mpi/dspevx_interface.mod")
function(set_fortran_module_path target)
    set_property(TARGET ${target} PROPERTY Fortran_MODULE_DIRECTORY "${Fortran_MODULE_DIRECTORY_root}/${target}")
endfunction()
function(setup_fortran_modules target)
    set_fortran_module_path(${target})
    install(DIRECTORY "${Fortran_MODULE_DIRECTORY_root}/${target}" DESTINATION lib
        FILES_MATCHING PATTERN "*.mod")
endfunction()
function(target_link_libraries_Fortran target mode)
    target_link_libraries(${target} ${mode} ${ARGN})
    foreach(lib IN LISTS ARGN)
        target_include_directories(${target} ${mode} $<TARGET_PROPERTY:${lib},Fortran_MODULE_DIRECTORY>)
    endforeach()
endfunction()


# We put the compiled binaries into the bin/ subdirectory of the build directory
# and libraries into the lib/ subdirectory.
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/bin/")
set(CMAKE_LIBRARY_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/lib/")
set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/lib/")
# To install the binaries into the standard <repo>/bin/ directory, you need to
# call `make install`.
if(CMAKE_INSTALL_PREFIX_INITIALIZED_TO_DEFAULT)
    set(CMAKE_INSTALL_PREFIX "${PROJECT_BINARY_DIR}/install" CACHE PATH "Install prefix" FORCE)
endif()

# Additional Fortran compiler flags.
#
# Production optimization and validation diagnostics are configured separately.
# No implicit SAVE or legacy syntax/argument compatibility switches are used.
#
# Note: optimization should be enabled on the Release target automatically.
#
# If need be, you can also set up linker flags. E.g.:
#
#     set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} -static-libgfortran")
#
# Compiler policy is owned by cmake/FortranProfiles.cmake.

message("Compiler flags etc. for this GRASP build:")
message("* CMAKE_BUILD_TYPE:                ${CMAKE_BUILD_TYPE}")
message("* CMAKE_Fortran_COMPILER:          ${CMAKE_Fortran_COMPILER}")
message("* CMAKE_Fortran_COMPILER_VERSION:  ${CMAKE_Fortran_COMPILER_VERSION}")
message("* CMAKE_Fortran_FLAGS:             ${CMAKE_Fortran_FLAGS}")
message("* CMAKE_Fortran_FLAGS_RELEASE:     ${CMAKE_Fortran_FLAGS_RELEASE}")
message("* CMAKE_Fortran_FLAGS_DEBUG:       ${CMAKE_Fortran_FLAGS_DEBUG}")
message("* CMAKE_EXE_LINKER_FLAGS:          ${CMAKE_EXE_LINKER_FLAGS}")
message("* CMAKE_STATIC_LINKER_FLAGS:       ${CMAKE_STATIC_LINKER_FLAGS}")
message("* CMAKE_RUNTIME_OUTPUT_DIRECTORY:  ${CMAKE_RUNTIME_OUTPUT_DIRECTORY}")
message("* CMAKE_LIBRARY_OUTPUT_DIRECTORY:  ${CMAKE_LIBRARY_OUTPUT_DIRECTORY}")
message("* CMAKE_ARCHIVE_OUTPUT_DIRECTORY:  ${CMAKE_ARCHIVE_OUTPUT_DIRECTORY}")
message("* CMAKE_POSITION_INDEPENDENT_CODE: ${CMAKE_POSITION_INDEPENDENT_CODE}")
message("* BLAS_LIBRARIES:                  ${BLAS_LIBRARIES}")
message("* BLAS_LINKER_FLAGS:               ${BLAS_LINKER_FLAGS}")
message("* LAPACK_LIBRARIES:                ${LAPACK_LIBRARIES}")
message("* LAPACK_LINKER_FLAGS:             ${LAPACK_LINKER_FLAGS}")

# GRASP libraries
add_subdirectory("rust")
add_subdirectory("src/lib/relatom_base")
add_subdirectory("src/lib/version")
add_subdirectory("src/lib/core")
add_subdirectory("src/lib/davidson_eigensolver")
add_subdirectory("src/lib/breit_angular_support")
add_subdirectory("src/lib/spin_angular")

# MPI support is enabled by default so the standard README build flow also
# produces the MPI-enabled programs when an MPI Fortran toolchain is available.
option(GRASP_BUILD_SERIAL_APPS "Build serial application targets alongside MPI programs" OFF)
if(GRASP_ENABLE_MPI)
    message("* GRASP_ENABLE_MPI:               ON")
    message("* MPI_Fortran_LIBRARIES:          ${MPI_Fortran_LIBRARIES}")
    message("* MPI_Fortran_INCLUDE_PATH:       ${MPI_Fortran_INCLUDE_PATH}")
    message("* MPI_Fortran_COMPILE_FLAGS:      ${MPI_Fortran_COMPILE_FLAGS}")
    message("* MPI_Fortran_LINK_FLAGS:         ${MPI_Fortran_LINK_FLAGS}")
    add_subdirectory("src/lib/mpi")
else()
    if(GRASP_OPENMPI_OSC_SM STREQUAL "AUTO")
        set(GRASP_OPENMPI_OSC_SM OFF CACHE BOOL "Use the Open MPI osc/sm component" FORCE)
    endif()
    message("* GRASP_ENABLE_MPI:               OFF")
    message("MPI support disabled. Not building src/lib/mpi or MPI-dependent programs.")
endif()
if(GRASP_OPENMPI_OSC_SM AND NOT TARGET mpi_module)
    message(FATAL_ERROR "GRASP_OPENMPI_OSC_SM requires an MPI-enabled Suite build with Open MPI.")
endif()

message("* GRASP_BUILD_SERIAL_APPS:        ${GRASP_BUILD_SERIAL_APPS}")

# Register each family once, independently of its serial and MPI entry points.
add_subdirectory("src/apps/biorthtransform")
add_subdirectory("src/apps/spin-angular")
add_subdirectory("src/apps/ci-solver")
add_subdirectory("src/apps/mcdhf")
add_subdirectory("src/apps/transition")

# GRASP application programs
add_subdirectory("src/apps/nucleus")
add_subdirectory("src/apps/gj")
add_subdirectory("src/apps/hyperfine")
add_subdirectory("src/apps/radial-density")
add_subdirectory("src/apps/isotope")
add_subdirectory("src/apps/jj2lsj")
add_subdirectory("src/apps/energy-levels")
add_subdirectory("src/apps/wavefunction-quality")
# add_subdirectory("src/apps/rhfszeeman95")

if(GRASP_BUILD_SERIAL_APPS)
    add_subdirectory("src/apps/wfn-estimator")
    add_subdirectory("src/apps/wfn-merge")
endif()

# Reject stale opt-in requests after the CSFG source and targets were removed.
if(GRASP_BUILD_CSFG)
    message(FATAL_ERROR "CSFG support has been removed; build the ordinary suite instead.")
endif()

# Program diagnostics are independent of compiler checks and never installed.
option(RELATOM_BUILD_DIAGNOSTICS "Build standalone calculation diagnostics" OFF)
if(RELATOM_BUILD_DIAGNOSTICS OR RELATOM_BUILD_ANGULAR_DIAGNOSTICS OR BUILD_TESTING)
    add_subdirectory("src/diagnostics")
endif()

# Unit and integration tests
if(BUILD_TESTING)
    add_subdirectory("test")
endif()

# We use the CMakeLists.txt so that the user could easily add additional targets
# to the GRASP build, such as additional (external) GRASP programs that need to
# be linked agains the GRASP libraries.
#
# We also set the GRASP variable that the user-defined targets can use to figure
# out where the root of the GRASP source tree is.
set(GJ_REGRESSION_CASE "test")
set(GJ_REGRESSION_DATA_DIR "${PROJECT_SOURCE_DIR}/data")
set(GJ_REGRESSION_SCRIPT "${PROJECT_SOURCE_DIR}/tests/gj_regression.sh")
set(GJ_MPI_REGRESSION_SCRIPT "${PROJECT_SOURCE_DIR}/tests/gj_mpi_regression.sh")
if(BUILD_TESTING AND TARGET gj
   AND EXISTS "${GJ_REGRESSION_SCRIPT}"
   AND EXISTS "${GJ_REGRESSION_DATA_DIR}/nucleus.nml"
   AND EXISTS "${GJ_REGRESSION_DATA_DIR}/${GJ_REGRESSION_CASE}.c"
   AND EXISTS "${GJ_REGRESSION_DATA_DIR}/${GJ_REGRESSION_CASE}.m"
   AND EXISTS "${GJ_REGRESSION_DATA_DIR}/${GJ_REGRESSION_CASE}.w"
   AND EXISTS "${GJ_REGRESSION_DATA_DIR}/${GJ_REGRESSION_CASE}.gj")
    add_test(
        NAME gj_regression_${GJ_REGRESSION_CASE}
        COMMAND
            "${GJ_REGRESSION_SCRIPT}"
            "$<TARGET_FILE:gj>"
            "${GJ_REGRESSION_DATA_DIR}"
            "${GJ_REGRESSION_CASE}"
            "${PROJECT_BINARY_DIR}/tests/gj_regression_${GJ_REGRESSION_CASE}"
    )
endif()
if(BUILD_TESTING AND TARGET gj_mpi
   AND EXISTS "${GJ_MPI_REGRESSION_SCRIPT}"
   AND EXISTS "${GJ_REGRESSION_DATA_DIR}/nucleus.nml"
   AND EXISTS "${GJ_REGRESSION_DATA_DIR}/${GJ_REGRESSION_CASE}.c"
   AND EXISTS "${GJ_REGRESSION_DATA_DIR}/${GJ_REGRESSION_CASE}.m"
   AND EXISTS "${GJ_REGRESSION_DATA_DIR}/${GJ_REGRESSION_CASE}.w"
   AND EXISTS "${GJ_REGRESSION_DATA_DIR}/${GJ_REGRESSION_CASE}.gj"
   AND MPIEXEC_EXECUTABLE
   AND MPIEXEC_NUMPROC_FLAG)
    add_test(
        NAME gj_mpi_regression_${GJ_REGRESSION_CASE}
        COMMAND
            "${GJ_MPI_REGRESSION_SCRIPT}"
            "${MPIEXEC_EXECUTABLE}"
            "${MPIEXEC_NUMPROC_FLAG}"
            "2"
            "$<TARGET_FILE:gj_mpi>"
            "${GJ_REGRESSION_DATA_DIR}"
            "${GJ_REGRESSION_CASE}"
            "${PROJECT_BINARY_DIR}/tests/gj_mpi_regression_${GJ_REGRESSION_CASE}"
    )
endif()

set(GRASP ${PROJECT_SOURCE_DIR})
unset(GRASP_CMakeLists_user CACHE)
find_file(GRASP_CMakeLists_user "CMakeLists.user" ${PROJECT_SOURCE_DIR})
if(NOT "${GRASP_CMakeLists_user}" STREQUAL "GRASP_CMakeLists_user-NOTFOUND")
    include(${GRASP_CMakeLists_user})
endif()

include(cmake/FortranAcceptance.cmake)
