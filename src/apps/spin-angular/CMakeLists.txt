option(RELATOM_BUILD_ANGULAR_DIAGNOSTICS "Build separate angular diagnostic tools" OFF)
include(runtime.cmake)
add_subdirectory(common)

if(GRASP_BUILD_SERIAL_APPS)
    add_subdirectory(serial)
endif()
if(TARGET mpi_module)
    add_subdirectory(mpi)
endif()


# Check every private interface in both builds. The source-ownership
# test also checks upper-level arguments for silent forwarding.
if(GRASP_DIAGNOSTIC_BUILD)
    foreach(component IN ITEMS angular_runtime angular_mpi_runtime rangular_support spin-angular spin-angular_mpi)
        if(TARGET ${component})
            target_compile_options(${component} PRIVATE
                $<$<COMPILE_LANG_AND_ID:Fortran,GNU>:-Werror=unused-dummy-argument>)
        endif()
    endforeach()
endif()
