module mpi_work_paths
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
        use mpi_state, only: mpi_abort, mpi_allreduce, mpi_barrier, mpi_character, mpi_comm_world, mpi_error_code, &
            mpi_in_place, mpi_integer, mpi_process_count, mpi_rank, mpi_recv, mpi_send, mpi_status_ignore, mpi_sum
        use mpi_change_directory, only: change_mpi_directory
        use mpi_current_directory, only: get_mpi_working_directory
        use mpi_make_directory, only: create_mpi_directory
        implicit none (type, external)

        ! Arguments and local declarations
        integer :: disk_configuration_unit
        character(len=*), intent(out):: startup_directory, serial_io_directory, rank_scratch_root
        integer :: directory_status_sum, mpi_return_code
        ! Workers receive the configured scratch root in a fixed-width field.
        integer, parameter:: scratch_path_capacity = 128
        character(len=scratch_path_capacity) :: scratch_path
        character(:), allocatable :: rank_work_directory
        integer ::   scratch_path_length, destination_rank, startup_directory_length
        logical :: disks_file_exists
        character(:), allocatable :: scratch_environment_path, user_name

        call get_mpi_working_directory (startup_directory,startup_directory_length)

        if (mpi_rank == 0) then
            inquire(file="disks",exist=disks_file_exists)
            if(disks_file_exists) then
                ! Read the serial I/O path, the rank 0 scratch root, then one scratch root per worker in rank order.
                open (newunit=disk_configuration_unit, file="disks", status="old")
                read (disk_configuration_unit,*) serial_io_directory
                read (disk_configuration_unit,*) rank_scratch_root
                do destination_rank = 1, mpi_process_count - 1
                    read (disk_configuration_unit,*) scratch_path
                    call mpi_send (scratch_path, scratch_path_capacity, mpi_character, destination_rank, destination_rank, &
                        mpi_comm_world, mpi_return_code)
                end do
                scratch_path = rank_scratch_root
                close (disk_configuration_unit)
            else
                serial_io_directory = startup_directory
                ! Use MPI_TMP for all ranks when disks is absent. Fall back to /scratch/$USER.
                if(.not.getenv_allocating("MPI_TMP", scratch_environment_path)) then
                    write (error_unit, *)  " warning041 cannot read MPI_TMP, rank = ", mpi_rank
                    write (error_unit, *)  " warning041 using /scratch/USER for MPI work directories"

                    if(.not.getenv_allocating("USER", user_name)) then
                        write (error_unit, *)  " error061 cannot read USER for the MPI work directory, rank = ", mpi_rank
                        write (error_unit, *)  " error061 MPI work directory setup failed, calling MPI_ABORT"
                        flush (error_unit)
                        call mpi_abort(mpi_comm_world, mpi_error_code, mpi_return_code)
                    end if

                    scratch_environment_path = "/scratch/"//user_name
                end if
                if(len(scratch_environment_path) > scratch_path_capacity) then
                    write (error_unit, *)  " error062 MPI_TMP path is too long, rank = ", mpi_rank
                    write (error_unit, *)  " error062 MPI work directory setup failed, calling MPI_ABORT"
                    flush (error_unit)
                    call mpi_abort(mpi_comm_world, mpi_error_code, mpi_return_code)
                end if

                rank_scratch_root = scratch_environment_path
                scratch_path = scratch_environment_path
                do destination_rank = 1, mpi_process_count - 1
                    call mpi_send (scratch_path, scratch_path_capacity, mpi_character, destination_rank, destination_rank, &
                        mpi_comm_world, mpi_return_code)
                end do
            end if
        else
            if (mpi_process_count > 1) then
                call mpi_recv (scratch_path, scratch_path_capacity, mpi_character, 0, mpi_rank, &
                    mpi_comm_world, mpi_status_ignore, mpi_return_code)
            end if
        end if
        scratch_path_length = len_trim (scratch_path)

        call enter_or_create(scratch_path(:scratch_path_length), mpi_error_code)
        if (mpi_error_code /= 0) then
            write (error_unit, *)  " error161 cannot enter MPI scratch directory ", trim(scratch_path), ", rank = ", mpi_rank
        else
            rank_work_directory = mpi_scratch_directory(startup_directory, scratch_path, mpi_rank)
            call enter_or_create(rank_work_directory, mpi_error_code)
            if (mpi_error_code /= 0) write (error_unit, *)  " error183 cannot enter MPI rank directory ", rank_work_directory
        end if

        ! Count ranks that could not enter their work directories and abort collectively on any failure.
        directory_status_sum = merge(1, 0, mpi_error_code /= 0)
        call mpi_barrier(mpi_comm_world, mpi_return_code)
        call mpi_allreduce (mpi_in_place,directory_status_sum,1, &
            mpi_integer, mpi_sum, mpi_comm_world, mpi_return_code)
        if (directory_status_sum /= 0) then
            write (error_unit, *)  " error201 MPI work directory setup status = ", mpi_error_code, ", rank = ", mpi_rank
            if (mpi_rank == 0) then
                write (error_unit, *)  " error201 MPI work directory setup failed, rank = ", mpi_rank
            end if
            flush (error_unit)
            call mpi_abort(mpi_comm_world, 1, mpi_return_code)
        end if

        rank_scratch_root = scratch_path
        return

    contains

        ! A successful chdir consumes a relative path. Retry only while still in the original directory.
        subroutine enter_or_create(directory_path, directory_operation_status)
            character(*), intent(in) :: directory_path
            integer, intent(out) :: directory_operation_status
            integer :: retry_attempt

            call change_mpi_directory(directory_path, len(directory_path), directory_operation_status)
            do retry_attempt = 1, 3
                if (directory_operation_status == 0) return
                call create_mpi_directory(directory_path, len(directory_path), directory_operation_status)
                ! Another rank may have created the same root concurrently.
                call change_mpi_directory(directory_path, len(directory_path), directory_operation_status)
            end do
        end subroutine enter_or_create

        ! Read an environment value into an exactly sized allocation. An absent value leaves it intact.
        function getenv_allocating(variable_name, value) result(is_defined)
            ! Arguments
            logical :: is_defined
            character(*), intent(in) :: variable_name
            character(:), allocatable, intent(inout) :: value

            ! Local declarations
            integer :: value_length, environment_status
            character(1) :: probe_value

            ! The one-character probe obtains the length even if the value is truncated.
            call get_environment_variable(variable_name, probe_value, value_length, environment_status)
            if(environment_status > 0) then
                is_defined = .false.
                return
            end if
            if(allocated(value)) then
                if(len(value) /= value_length) deallocate(value)
            end if
            if(.not.allocated(value)) allocate(character(value_length) :: value)
            if(value_length > 0) then
                call get_environment_variable(variable_name, value, value_length, environment_status)
            end if
            is_defined = .true.
        end function getenv_allocating

    end subroutine prepare_mpi_work_directories
end module mpi_work_paths
