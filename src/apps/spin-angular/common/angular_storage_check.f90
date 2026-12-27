! Check the filesystem holding the unpublished shard before each write.
module angular_storage_check
    use iso_fortran_env, only: int64
    use iso_c_binding, only: c_char, c_int64_t, c_null_char
    use input_error_handling, only: fail_file_io
    implicit none (type, external)
    private
    public :: check_storage
    interface
        subroutine storage_available(path,bytes,descriptors) bind(c,name="angular_storage_available")
            import c_char,c_int64_t
            implicit none (type, external)
            character(kind=c_char), intent(in) :: path(*)
            integer(c_int64_t), intent(out) :: bytes,descriptors
        end subroutine
    end interface
contains
    subroutine check_storage(path,needed,files,block)
        character(*), intent(in) :: path
        integer(int64), intent(in) :: needed
        integer, intent(in) :: files,block
        character(128) :: message
        integer(int64) :: free,descriptors
        integer :: slash
        if (needed < 0) call fail_file_io("Angular window",0,"Disk size overflow",block)
        slash = scan(path,"/",back=.true.)
        call storage_available(path(:slash)//"."//c_null_char,free,descriptors)
        if (free >= 0 .and. needed > free) then
            write(message,'(a,i0,a,i0)') "Disk bytes needed=",needed," available=",free
            call fail_file_io("Angular window",0,trim(message),block)
        end if
        if (descriptors >= 0 .and. files > descriptors) &
            call fail_file_io("Angular window",0,"Insufficient file descriptors",block)
    end subroutine
end module angular_storage_check
