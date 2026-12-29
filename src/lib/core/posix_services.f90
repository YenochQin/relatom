! Wrap POSIX process, filesystem, and directory operations for Fortran callers.
module posix_services
    ! Module dependencies
    use iso_c_binding, only: c_char, c_int, c_size_t, c_ptr, c_null_char, c_associated, c_null_ptr, c_f_pointer
    implicit none (type, external)

    ! Module interface
    private
    public :: read_random_identity, open_receipt, publish_receipt, rename_file
    public :: run_shell, change_directory, working_directory, make_directory

    public :: stream_size_limit, stream_stored_size, stream_create_directory, stream_file_identity
    public :: get_process_id, unlink_file, publish_exclusive, sync_path, try_stream_lock, close_descriptor, check_target

    ! Procedure interfaces
    interface
        function stream_file_identity(path,identity) bind(c) result(status)
            use, intrinsic :: iso_c_binding, only: c_int64_t
            import c_char, c_int
            implicit none (type, external)
            character(kind=c_char), intent(in) :: path(*)
            integer(c_int64_t), intent(out) :: identity(2)
            integer(c_int) :: status
        end function
        function stream_create_directory(path) bind(c) result(status)
            import c_char, c_int
            implicit none (type, external)
            character(kind=c_char), intent(in) :: path(*)
            integer(c_int) :: status
        end function
        function stream_stored_size(path,bytes) bind(c) result(status)
            use, intrinsic :: iso_c_binding, only: c_int64_t
            import c_char, c_int
            implicit none (type, external)
            character(kind=c_char), intent(in) :: path(*)
            integer(c_int64_t), intent(out) :: bytes
            integer(c_int) :: status
        end function
        function stream_size_limit() bind(c) result(limit)
            use, intrinsic :: iso_c_binding, only: c_int64_t
            implicit none (type, external)
            integer(c_int64_t) :: limit
        end function
        function get_process_id() bind(c, name="getpid") result(status)
            import c_char, c_int
            implicit none (type, external)
            integer(c_int) :: status
        end function
        function unlink_file(path) bind(c, name="stream_unlink") result(status)
            import c_char, c_int
            implicit none (type, external)
            character(kind=c_char), intent(in) :: path(*)
            integer(c_int) :: status
        end function
        function publish_exclusive(source, target) bind(c, name="stream_publish_exclusive") result(status)
            import c_char, c_int
            implicit none (type, external)
            character(kind=c_char), intent(in) :: source(*), target(*)
            integer(c_int) :: status
        end function
        function sync_path(path) bind(c, name="stream_sync") result(status)
            import c_char, c_int
            implicit none (type, external)
            character(kind=c_char), intent(in) :: path(*)
            integer(c_int) :: status
        end function
        function try_stream_lock(path) bind(c, name="stream_lock") result(status)
            import c_char, c_int
            implicit none (type, external)
            character(kind=c_char), intent(in) :: path(*)
            integer(c_int) :: status
        end function
        function close_descriptor(fd) bind(c, name="close") result(status)
            import c_char, c_int
            implicit none (type, external)
            integer(c_int), value :: fd
            integer(c_int) :: status
        end function
        function check_target(path) bind(c, name="stream_check_target") result(status)
            import c_char, c_int
            implicit none (type, external)
            character(kind=c_char), intent(in) :: path(*)
            integer(c_int) :: status
        end function
        function rename_file(source, destination) bind(c, name="rename") result(status)
            import c_char, c_int
            implicit none (type, external)
            character(kind=c_char), intent(in) :: source(*), destination(*)
            integer(c_int) :: status
        end function
        function c_system(command) bind(c, name="system") result(status)
            ! Module dependencies
            import c_char, c_int
            implicit none (type, external)

            ! Arguments
            character(kind=c_char), intent(in) :: command(*)
            integer(c_int) :: status
        end function c_system
        function c_chdir(path) bind(c, name="chdir") result(status)
            ! Module dependencies
            import c_char, c_int
            implicit none (type, external)

            ! Arguments
            character(kind=c_char), intent(in) :: path(*)
            integer(c_int) :: status
        end function c_chdir
        function c_getcwd(buffer, capacity) bind(c, name="getcwd") result(address)
            ! Module dependencies
            import c_size_t, c_ptr
            implicit none (type, external)

            ! Arguments
            type(c_ptr), value :: buffer
            integer(c_size_t), value :: capacity
            type(c_ptr) :: address
        end function c_getcwd
        function c_strlen(address) bind(c, name="strlen") result(length)
            import c_ptr, c_size_t
            implicit none (type, external)
            type(c_ptr), value :: address
            integer(c_size_t) :: length
        end function c_strlen
        subroutine c_free(address) bind(c, name="free")
            import c_ptr
            implicit none (type, external)
            type(c_ptr), value :: address
        end subroutine c_free
    end interface
contains
    ! Disable read-ahead on this private stream. A buffered Fortran read
    ! can fetch 128 KiB of entropy for each 16-byte staging identity.
    subroutine read_random_identity(identity, status, message)
        use, intrinsic :: iso_fortran_env, only: int64
        use, intrinsic :: iso_c_binding, only: c_sizeof
        integer(int64), intent(out) :: identity(2)
        integer, intent(out) :: status
        character(*), intent(out) :: message
        type(c_ptr) :: file
        integer(c_size_t) :: count
        interface
            function open_random(path,mode) bind(c,name="fopen") result(handle)
                import :: c_ptr,c_char
                implicit none (type, external)
                character(kind=c_char), intent(in) :: path(*),mode(*)
                type(c_ptr) :: handle
            end function
            subroutine set_buffer(handle,buffer) bind(c,name="setbuf")
                import :: c_ptr
                implicit none (type, external)
                type(c_ptr), value :: handle,buffer
            end subroutine
            function read_random(data,width,items,handle) bind(c,name="fread") result(n)
                import :: c_ptr,c_size_t
                implicit none (type, external)
                type(*) :: data(*)
                integer(c_size_t), value :: width,items
                type(c_ptr), value :: handle
                integer(c_size_t) :: n
            end function
            function close_random(handle) bind(c,name="fclose") result(code)
                import :: c_ptr,c_int
                implicit none (type, external)
                type(c_ptr), value :: handle
                integer(c_int) :: code
            end function
        end interface

        file = open_random("/dev/urandom"//c_null_char,"rb"//c_null_char)
        if (.not.c_associated(file)) then
            status = 1
            message = "Cannot open system random source"
            return
        end if
        call set_buffer(file,c_null_ptr)
        count = read_random(identity,1_c_size_t,c_sizeof(identity),file)
        status = close_random(file)
        message = ""
        if (count /= c_sizeof(identity)) then
            status = 1
            message = "Incomplete staging identity from system random source"
        else if (status /= 0) then
            message = "Cannot close system random source"
        end if
    end subroutine read_random_identity

    ! Stage next to the destination so the completion record becomes visible only after close.
    subroutine open_receipt(unit, path, staging_path)
        use, intrinsic :: iso_fortran_env, only: int64
        use input_error_handling, only: open_required_file
        integer, intent(out) :: unit
        character(*), intent(in) :: path
        character(:), allocatable, intent(out) :: staging_path
        integer(int64) :: ticks
        character(32) :: suffix

        call system_clock(ticks)
        write(suffix, "(i0)") ticks
        staging_path = path//".part."//trim(suffix)
        call open_required_file(unit, staging_path, action="write", status="new")
    end subroutine

    subroutine publish_receipt(unit, staging_path, path)
        use input_error_handling, only: close_output, fail_file_io
        integer, intent(in) :: unit
        character(*), intent(in) :: staging_path, path
        integer(c_int) :: status

        call close_output(unit, staging_path)
        status = rename_file(staging_path//c_null_char, path//c_null_char)
        if (status /= 0) call fail_file_io("Publishing "//path, int(status), "Cannot rename "//staging_path)
    end subroutine


    ! Return the raw wait status from POSIX system.
    integer function run_shell(command) result(raw_wait_status)
        ! Arguments
        character(*), intent(in) :: command

        ! Local declarations
        character(kind=c_char) :: c_command(len_trim(command)+1)
        integer :: character_index, command_length
        command_length = len_trim(command)
        do character_index = 1, command_length
            c_command(character_index) = command(character_index:character_index)
        end do
        c_command(command_length+1) = c_null_char
        raw_wait_status = c_system(c_command)
    end function run_shell

    integer function change_directory(path) result(status)
        ! Arguments
        character(*), intent(in) :: path

        ! Local declarations
        character(kind=c_char) :: c_path(len_trim(path)+1)
        integer :: character_index, path_length
        path_length = len_trim(path)
        do character_index = 1, path_length
            c_path(character_index) = path(character_index:character_index)
        end do
        c_path(path_length+1) = c_null_char
        status = c_chdir(c_path)
    end function change_directory

    ! Darwin and glibc allocate the complete, NUL-terminated name for getcwd(NULL, 0).
    ! A failed lookup returns length zero. Never copy a partial name to the caller.
    integer function working_directory(path, path_length) result(directory_status)
        character(*), intent(out) :: path
        integer, optional, intent(out) :: path_length
        character(kind=c_char), pointer :: c_path(:)
        type(c_ptr) :: buffer_address
        integer :: actual_length, character_index

        path = ""
        if (present(path_length)) path_length = 0
        directory_status = 1
        buffer_address = c_getcwd(c_null_ptr, 0_c_size_t)
        if (.not. c_associated(buffer_address)) return
        actual_length = int(c_strlen(buffer_address))
        if (present(path_length)) path_length = actual_length
        if (actual_length <= len(path)) then
            call c_f_pointer(buffer_address, c_path, [actual_length])
            do character_index = 1, actual_length
                path(character_index:character_index) = c_path(character_index)
            end do
            directory_status = 0
        end if
        call c_free(buffer_address)
    end function working_directory

    ! Quote the path as one shell argument, including any literal single quotes.
    subroutine make_directory(path, status)
        ! Arguments
        character(*), intent(in) :: path
        integer, intent(out) :: status

        ! Local declarations
        character(*), parameter :: command_prefix = "mkdir -p -m 775 -- '"
        character(5*len_trim(path)+len(command_prefix)+1) :: command
        integer :: character_index, command_length
        command = command_prefix
        command_length = len(command_prefix)
        do character_index = 1, len_trim(path)
            if (path(character_index:character_index) == "'") then
                command(command_length+1:command_length+5) = "'"//achar(34)//"'"//achar(34)//"'"
                command_length = command_length+5
            else
                command(command_length+1:command_length+1) = path(character_index:character_index)
                command_length = command_length+1
            end if
        end do
        command(command_length+1:command_length+1) = "'"
        status = run_shell(command(:command_length+1))
    end subroutine make_directory
end module posix_services
