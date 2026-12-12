program system_paths
    use posix_services, only: run_shell, working_directory
    use mpi_change_directory, only: change_mpi_directory
    use mpi_current_directory, only: get_mpi_working_directory
    use mpi_make_directory, only: create_mpi_directory
    implicit none (type, external)
    character(4096) :: before, after
    character(1) :: short
    character(*), parameter :: nested = "parent with space/quote'and;$literal"
    integer :: status, length, unit

    call get_mpi_working_directory(before,length)
    if (length /= len_trim(before)) error stop "cwd length"
    if (run_shell("exit 7") /= 1792) error stop "shell wait status changed"
    call create_mpi_directory(nested,len(nested),status)
    if (status /= 0) error stop "quoted mkdir failed"
    call create_mpi_directory(nested,len(nested),status)
    if (status /= 0) error stop "mkdir not idempotent"
    call change_mpi_directory(nested,len(nested),status)
    if (status /= 0) error stop "chdir failed"
    call get_mpi_working_directory(after,length)
    if (trim(after) /= trim(before)//"/"//nested) error stop "cwd changed incorrectly"
    status = working_directory(short, length)
    if (status == 0 .or. short /= '' .or. length /= len_trim(after)) error stop "short cwd buffer accepted"
    open(newunit=unit,file="regular-file",status="new")
    close(unit)
    call create_mpi_directory("regular-file/child",len("regular-file/child"),status)
    if (status == 0) error stop "mkdir through regular file accepted"
    call change_mpi_directory("missing-directory",len("missing-directory"),status)
    if (status == 0) error stop "missing directory accepted"
    call get_mpi_working_directory(after,length)
    if (trim(after) /= trim(before)//"/"//nested) error stop "failed chdir changed cwd"
    call change_mpi_directory(before,len_trim(before),status)
    if (status /= 0) error stop "restore cwd failed"
end program system_paths
