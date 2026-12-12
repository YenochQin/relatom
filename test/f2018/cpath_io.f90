program cpath_io
    use, intrinsic :: iso_fortran_env, only: int64
    use grasp_parameters, only: max_path_length
    use mpi_state, only: mpi_process_count, mpi_rank, processor_name, processor_name_length
    use mpi_work_paths, only: mpi_scratch_directory
    use mpi_utilities, only: initialize_mpi_runtime_with_status, finish_mpi_application
    use mpi_change_directory, only: change_mpi_directory
    use mpi_current_directory, only: get_mpi_working_directory
    implicit none (type, external)
    character(max_path_length) :: startdir, permdir, tmpdir, expected
    character(2*max_path_length+5) :: current
    integer :: status, length
    integer(int64) :: start_ticks

    call initialize_mpi_runtime_with_status (mpi_rank, mpi_process_count, processor_name, processor_name_length, &
        start_ticks, startdir, permdir, tmpdir, "CPATH_IO")
    if (command_argument_count() == 0) then
        call get_environment_variable("MPI_TMP", expected, status=status)
    else
        call get_command_argument(mpi_rank + 1, expected, status=status)
    end if
    if (status /= 0) error stop 'CPATH expected root'
    if (len(mpi_scratch_directory(startdir, repeat("x", max_path_length), 1000)) /= &
        len_trim(startdir) + 1 + max_path_length + len("/1000")) error stop "CPATH derived length"
    if (mpi_scratch_directory(startdir, "relative", 1000) /= trim(startdir)//"/relative/1000") &
        error stop "CPATH four-digit global rank"
    if (trim(tmpdir) /= trim(expected)) error stop "CPATH temporary root"
    call get_mpi_working_directory(current, length)
    if (trim(current) /= mpi_scratch_directory(startdir, expected, mpi_rank)) error stop "CPATH rank directory"
    if (mpi_rank == 0) then
        expected = startdir
        if (command_argument_count() > 0) call get_command_argument(mpi_process_count + 1, expected, status=status)
        if (status /= 0 .or. permdir /= expected) error stop "CPATH permanent directory"
    end if
    call change_mpi_directory(startdir, len_trim(startdir), status)
    if (status /= 0) error stop "CPATH restore working directory"
    call get_mpi_working_directory(current, length)
    if (current /= startdir) error stop "CPATH restored directory"
    if (mpi_process_count == 4 .and. mpi_rank == mpi_process_count - 1) then
        call execute_command_line("sleep 2", exitstat=status)
        if (status /= 0) error stop "CPATH worker delay"
    end if
    call finish_mpi_application (mpi_rank, start_ticks)
end program cpath_io
