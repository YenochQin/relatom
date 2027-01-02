add_library(mpi_module STATIC
    mpi_memory_constraints.f90
    mpi_grant_layout.f90
    mpi_memory_domain.f90
    mpi_csf_storage.f90
    mpi_angular_shards.f90
    mpi_csf_block_input.f90
    mpi_csf_collectives.f90
    mpi_shared_csf_descriptors.f90
    mpi_csf_basis_input.f90
    mpi_rmcdhf_csf_input.f90
    mpi_radial_grid_factors.f90
    mpi_relativity.f90
    mpi_io_errors.f90
    mpi_memory_budget.f90
    mpi_solver_memory.f90
    mpi_element_counts.f90
    mpi_mcp_calculation_input.f90
    mpi_state.f90
    mpi_radial_status.f90
    mpi_partner_merge.f90
    mpi_origin_partners.f90
    mpi_runtime.f90
    mpi_run_logging.f90
    mpi_utilities.f90
    mpi_reuse_checksum.f90
    mpi_work_paths.f90
    mpi_application_config.f90
    mpi_calculation_state.f90
    mpi_davidson.f90
    mpi_davidson_exchange.f90
    mpi_davidson_transport.f90
    mpi_initial_eigenvectors.f90
    mpi_radial_wavefunction_reader.f90
    mpi_nucleus_input.f90
    mpi_radial_wavefunction_file.f90
    mpi_sparse_matrix_product.f90
    mpi_change_directory.f90
    mpi_current_directory.f90
    mpi_make_directory.f90
)
setup_fortran_modules(mpi_module)
target_link_libraries_Fortran(mpi_module PRIVATE relatom_base core davidson_eigensolver)
target_link_libraries(mpi_module PUBLIC MPI::MPI_Fortran)

set_source_files_properties(mpi_runtime.f90 PROPERTIES Fortran_PREPROCESS ON)
if(GRASP_OPENMPI_OSC_SM)
    include(CheckSourceCompiles)
    block()
        set(CMAKE_REQUIRED_LIBRARIES MPI::MPI_Fortran)
        set(CMAKE_REQUIRED_QUIET TRUE)
        check_source_compiles(Fortran [=[
program check_openmpi
    use mpi_f08, only: ompi_major_version
    implicit none
    print *, ompi_major_version
end program check_openmpi
]=] GRASP_MPI_IS_OPENMPI)
        if(GRASP_OPENMPI_OSC_SM STREQUAL "AUTO")
            if(GRASP_MPI_IS_OPENMPI)
                set(GRASP_OPENMPI_OSC_SM ON CACHE BOOL "Use the Open MPI osc/sm component" FORCE)
            else()
                set(GRASP_OPENMPI_OSC_SM OFF CACHE BOOL "Use the Open MPI osc/sm component" FORCE)
            endif()
        elseif(NOT GRASP_MPI_IS_OPENMPI)
            message(FATAL_ERROR "GRASP_OPENMPI_OSC_SM requires Open MPI's mpi_f08 module.")
        endif()
    endblock()
endif()
if(GRASP_OPENMPI_OSC_SM)
    set_property(SOURCE mpi_runtime.f90 APPEND PROPERTY COMPILE_DEFINITIONS GRASP_OPENMPI_OSC_SM)
endif()

retire_fortran_modules("mpi_module" mpi_indexed_mcp)
install(TARGETS mpi_module DESTINATION lib/)
