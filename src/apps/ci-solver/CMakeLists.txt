add_subdirectory(common)

if(GRASP_BUILD_SERIAL_APPS)
    add_subdirectory(serial)
endif()
if(TARGET mpi_module)
    add_subdirectory(mpi)
endif()
