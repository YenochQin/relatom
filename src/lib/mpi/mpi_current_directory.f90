module mpi_current_directory
    implicit none (type, external)

    ! Module interface
    private
    public :: get_mpi_working_directory
contains
    ! A single rank can fail before the other ranks enter a collective.
    subroutine get_mpi_working_directory (directory_path,path_length)

        ! Module dependencies
        use mpi_state, only: mpi_rank
        use posix_services, only: working_directory
        use iso_fortran_env, only: error_unit
        use input_error_handling, only: check_path_length
        use mpi_io_errors, only: abort_input_mpi
        implicit none (type, external)

        ! Arguments
        character(len=*), intent(out):: directory_path
        integer, intent(out):: path_length

        ! Local declarations
        integer :: getcwd_status

        getcwd_status = working_directory(directory_path, path_length)
        if (getcwd_status /= 0) then
            call check_path_length("Current working directory", path_length, len(directory_path), abort_input_mpi)
            write(error_unit, "(a,i0)") "Could not read the current working directory on mpi_rank = ", mpi_rank
            flush(error_unit)
            call abort_input_mpi()
            error stop 1
        end if
    end subroutine get_mpi_working_directory
end module mpi_current_directory
