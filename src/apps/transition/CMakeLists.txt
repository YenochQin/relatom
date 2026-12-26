# The common install also refreshes the serial library when enabled.
add_subdirectory(common)
if(TARGET mpi_module)
    add_subdirectory(mpi)
endif()
