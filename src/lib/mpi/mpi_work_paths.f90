module mpi_work_paths
    use mpi_io_errors, only: check_mpi_status
    use calculation_state_files, only: mpi_rank_label
    implicit none (type, external)

    ! Module interface
    private
    public :: prepare_mpi_work_directories, mpi_scratch_directory
contains
    ! Resolve a configured root from the launch directory, even after entering a rank directory.
    ! Omitting rank selects the root itself, e.g. to read an older flat file set.
    pure function mpi_scratch_directory(startup_directory, scratch_root, rank) result(path)
        character(*), intent(in) :: startup_directory, scratch_root
        integer, optional, intent(in) :: rank
        character(:), allocatable :: path

        path = trim(scratch_root)
        if (index(path, "/") /= 1) path = trim(startup_directory)//"/"//path
        if (present(rank)) path = path//"/"//mpi_rank_label(rank)
    end function mpi_scratch_directory

    ! Preserve the startup directory and select rank zero's serial I/O path.
    ! Enter each rank's numbered subdirectory and return the scratch root above it.
    subroutine prepare_mpi_work_directories (startup_directory, serial_io_directory, rank_scratch_root)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: error_unit
        use application_config, only: cfg_text
        use mpi_state, only: mpi_abort, mpi_allreduce, mpi_comm_world, mpi_error_code, &
            mpi_in_place, mpi_integer, mpi_rank, mpi_sum
        use input_error_handling, only: check_path_length
        use mpi_io_errors, only: abort_input_mpi
        use mpi_change_directory, only: change_mpi_directory
        use mpi_current_directory, only: get_mpi_working_directory
        use mpi_make_directory, only: create_mpi_directory
        implicit none (type, external)

        ! Arguments and local declarations
        character(len=*), intent(out) :: startup_directory, serial_io_directory, rank_scratch_root
        integer :: directory_status_sum, mpi_return_code, startup_directory_length
        character(:), allocatable :: scratch_root, rank_work_directory

        call get_mpi_working_directory(startup_directory, startup_directory_length)
        call check_path_length("Serial I/O", startup_directory_length, len(serial_io_directory), abort_input_mpi)
        serial_io_directory = startup_directory

        scratch_root = cfg_text("mpi_tmp")
        call check_path_length("mpi_tmp", len(scratch_root), len(rank_scratch_root), abort_input_mpi)
        rank_scratch_root = scratch_root
        rank_work_directory = mpi_scratch_directory(startup_directory, scratch_root, mpi_rank)
        call enter_or_create(rank_work_directory, mpi_error_code)
        if (mpi_error_code /= 0) write(error_unit, *) "error183 cannot enter MPI rank directory ", rank_work_directory

        ! Count ranks that could not enter their work directories and abort collectively on any failure.
        directory_status_sum = merge(1, 0, mpi_error_code /= 0)
        call mpi_allreduce (mpi_in_place,directory_status_sum,1, &
            mpi_integer, mpi_sum, mpi_comm_world, mpi_return_code)
        call check_mpi_status(mpi_return_code,"allreduce mpi_in_place")
        if (directory_status_sum /= 0) then
            write (error_unit, *)  " error201 MPI work directory setup status = ", mpi_error_code, ", rank = ", mpi_rank
            if (mpi_rank == 0) then
                write (error_unit, *)  " error201 MPI work directory setup failed, rank = ", mpi_rank
            end if
            flush (error_unit)
            call mpi_abort(mpi_comm_world, 1, mpi_return_code)
        end if

    contains

        ! mkdir -p creates the root and rank directory together. Another rank may create the root first.
        subroutine enter_or_create(directory_path, directory_operation_status)
            character(*), intent(in) :: directory_path
            integer, intent(out) :: directory_operation_status
            integer :: retry_attempt

            call change_mpi_directory(directory_path, len(directory_path), directory_operation_status)
            do retry_attempt = 1, 3
                if (directory_operation_status == 0) return
                call create_mpi_directory(directory_path, len(directory_path), directory_operation_status)
                call change_mpi_directory(directory_path, len(directory_path), directory_operation_status)
            end do
        end subroutine enter_or_create

    end subroutine prepare_mpi_work_directories
end module mpi_work_paths
