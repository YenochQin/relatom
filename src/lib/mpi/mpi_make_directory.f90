module mpi_make_directory
    implicit none (type, external)

    ! Module interface
    private
    public :: create_mpi_directory
contains
    ! Create a directory from the first path_length characters and return the system status.
    subroutine create_mpi_directory (directory_path, path_length, directory_status)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: error_unit
        use posix_services, only: make_directory
        implicit none (type, external)

        ! Arguments
        character(len=*), intent(in):: directory_path
        integer, intent(in):: path_length
        integer, intent(out):: directory_status

        call make_directory(directory_path(:path_length), directory_status)
        if (directory_status /= 0) then
            write(error_unit, "(a,i0,2a)") "mkdir failed with wait status ", directory_status, ": ", directory_path(:path_length)
        end if
    end subroutine create_mpi_directory
end module mpi_make_directory
