! Take the diagnostic flags from rank zero and broadcast them to every rank.
module configure_debug_output_mpi_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: configure_debug_output_mpi
contains

    subroutine configure_debug_output_mpi (debug_output_enabled, default_debug_path)
        ! Module dependencies
        use mpi_state, only: mpi_bcast, mpi_comm_world, mpi_error_code, mpi_logical, mpi_rank

        ! Procedure interfaces
        use configure_debug_output_interface, only: configure_debug_output

        ! Module dependencies
        use debug_output_settings, only: angular_debug_flags, general_debug_flags
        implicit none (type, external)

        ! Arguments
        logical :: debug_output_enabled
        character(len=*) :: default_debug_path

        if (mpi_rank == 0) then
            call configure_debug_output (debug_output_enabled, default_debug_path)
        end if
        call mpi_bcast (debug_output_enabled,1,mpi_logical,0,mpi_comm_world,mpi_error_code)
        call mpi_bcast (angular_debug_flags,5,mpi_logical,0,mpi_comm_world,mpi_error_code)
        call mpi_bcast (general_debug_flags,5,mpi_logical,0,mpi_comm_world,mpi_error_code)
        return
    end subroutine configure_debug_output_mpi
end module configure_debug_output_mpi_interface
