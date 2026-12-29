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
        use mpi_state, only: mpi_abort, mpi_allreduce, mpi_barrier, mpi_character, mpi_comm_world, mpi_error_code, &
            mpi_in_place, mpi_integer, mpi_process_count, mpi_rank, mpi_recv, mpi_send, mpi_status_ignore, mpi_sum
        use grasp_parameters, only: max_path_length
        use input_error_handling, only: read_input_record, check_path_length
        use mpi_io_errors, only: fail_input_io_mpi, abort_input_mpi
        use mpi_change_directory, only: change_mpi_directory
        use mpi_current_directory, only: get_mpi_working_directory
        use mpi_make_directory, only: create_mpi_directory
        implicit none (type, external)

        ! Arguments and local declarations
        integer :: disk_configuration_unit, io_status
        character(len=*), intent(out):: startup_directory, serial_io_directory, rank_scratch_root
        integer :: directory_status_sum, mpi_return_code
        ! Workers receive the configured scratch root in a fixed-width field.
        character(max_path_length) :: scratch_path
        character(:), allocatable :: rank_work_directory
        integer ::   scratch_path_length, destination_rank, startup_directory_length
        logical :: disks_file_exists
        character(:), allocatable :: scratch_environment_path, user_name

        call get_mpi_working_directory (startup_directory,startup_directory_length)

        serial_io_directory = ""
        if (mpi_rank == 0) then
            inquire(file="disks",exist=disks_file_exists)
            if(disks_file_exists) then
                ! Read the serial I/O path, the rank 0 scratch root, then one scratch root per worker in rank order.
                open (newunit=disk_configuration_unit, file="disks", status="old", action="read", iostat=io_status)
                if (io_status /= 0) call fail_input_io_mpi(io_status, -1, "Cannot open disks")
                call read_disk_path(serial_io_directory, "disks serial I/O")
                call read_disk_path(scratch_path, "disks rank 000")
            else
                call check_path_length("Serial I/O", startup_directory_length, len(serial_io_directory), abort_input_mpi)
                serial_io_directory = startup_directory
                ! Use MPI_TMP for all ranks when disks is absent. Fall back to /scratch/$USER.
                if(.not.getenv_allocating("MPI_TMP", scratch_environment_path)) then
                    write (error_unit, *)  " warning041 cannot read MPI_TMP, rank = ", mpi_rank
                    write (error_unit, *)  " warning041 using /scratch/USER for MPI work directories"

                    if(.not.getenv_allocating("USER", user_name)) then
                        write (error_unit, *)  " error061 cannot read USER for the MPI work directory, rank = ", mpi_rank
                        write (error_unit, *)  " error061 MPI work directory setup failed, calling MPI_ABORT"
                        flush (error_unit)
                        call mpi_abort(mpi_comm_world, 1, mpi_return_code)
                    end if

                    scratch_environment_path = "/scratch/"//user_name
                    call check_path_length("/scratch/$USER", len(scratch_environment_path), len(scratch_path), abort_input_mpi)
                else
                    call check_path_length("error062 MPI_TMP", len(scratch_environment_path), len(scratch_path), abort_input_mpi)
                end if
                scratch_path = scratch_environment_path
            end if
            call check_path_length("Scratch root", len_trim(scratch_path), len(rank_scratch_root), abort_input_mpi)
            rank_scratch_root = scratch_path
            do destination_rank = 1, mpi_process_count - 1
                if (disks_file_exists) call read_disk_path(scratch_path, "disks rank "//mpi_rank_label(destination_rank))
                call mpi_send(scratch_path, len(scratch_path), mpi_character, destination_rank, destination_rank, &
                    mpi_comm_world, mpi_return_code)
                call check_mpi_status(mpi_return_code,"send scratch_path")
            end do
            if (disks_file_exists) close(disk_configuration_unit)
        else
            call mpi_recv(scratch_path, len(scratch_path), mpi_character, 0, mpi_rank, &
                mpi_comm_world, mpi_status_ignore, mpi_return_code)
            call check_mpi_status(mpi_return_code,"recv scratch_path")
            call check_path_length("Scratch root", len_trim(scratch_path), len(rank_scratch_root), abort_input_mpi)
            rank_scratch_root = scratch_path
        end if
        scratch_path_length = len_trim(rank_scratch_root)

        call enter_or_create(rank_scratch_root(:scratch_path_length), mpi_error_code)
        if (mpi_error_code /= 0) then
            write (error_unit, *)  " error161 cannot enter MPI scratch directory ", trim(rank_scratch_root), &
                ", rank = ", mpi_rank
        else
            rank_work_directory = mpi_scratch_directory(startup_directory, rank_scratch_root, mpi_rank)
            call enter_or_create(rank_work_directory, mpi_error_code)
            if (mpi_error_code /= 0) write (error_unit, *)  " error183 cannot enter MPI rank directory ", rank_work_directory
        end if

        ! Count ranks that could not enter their work directories and abort collectively on any failure.
        directory_status_sum = merge(1, 0, mpi_error_code /= 0)
        call mpi_barrier(mpi_comm_world, mpi_return_code)
        call check_mpi_status(mpi_return_code,"barrier mpi_comm_world")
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

        ! Decode list-directed quoting into storage as large as the entire input record.
        subroutine read_disk_path(path, source)
            character(*), intent(out) :: path
            character(*), intent(in) :: source
            character(:), allocatable :: record, value
            character(256) :: message
            integer :: status

            do
                call read_input_record(disk_configuration_unit, record, status, message)
                if (status /= 0) call fail_input_io_mpi(status, disk_configuration_unit, source//": "//trim(message))
                if (len_trim(record) > 0) exit
            end do
            ! List-directed input treats an unquoted slash as end of input. Reject
            ! ambiguous records before a prefix can be used as a work directory.
            record = trim(adjustl(record))
            if (scan(record(:1), "'"//'"') == 0 .and. scan(record, "/ ,"//achar(9)) /= 0) &
                call fail_input_io_mpi(0, disk_configuration_unit, source//": quote the path")
            value = repeat(" ", len(record))
            read(record, *, iostat=status) value
            if (status /= 0) call fail_input_io_mpi(status, disk_configuration_unit, source)
            if (len_trim(value) == 0) call fail_input_io_mpi(0, disk_configuration_unit, source//": empty path")
            call check_path_length(source, len_trim(value), len(path), abort_input_mpi)
            path = value
        end subroutine read_disk_path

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
