! One sticky error for both direct and buffered writes.
module binary_stream_io
    use iso_fortran_env, only: int8, int64
    use binary_stream_codec, only: stream_error, set_stream_error
    implicit none (type, external)
    private
    public :: write_octets, flush_unit

    type, public :: stream_state
        type(stream_error) :: error
    end type
contains
    subroutine write_octets(state,unit,position,bytes,path,operation)
        type(stream_state), intent(inout) :: state
        integer, intent(in) :: unit
        integer(int64), intent(in) :: position
        integer(int8), intent(in) :: bytes(:)
        character(*), intent(in) :: path,operation
        integer :: status
        character(512) :: message
        write(unit,pos=position,iostat=status,iomsg=message) bytes
        if (status /= 0) call set_stream_error(state%error,operation,path,message,status)
    end subroutine

    subroutine flush_unit(state,unit,path)
        type(stream_state), intent(inout) :: state
        integer, intent(in) :: unit
        character(*), intent(in) :: path
        integer :: status
        character(512) :: message
        flush(unit,iostat=status,iomsg=message)
        if (status /= 0) call set_stream_error(state%error,"Flush",path,message,status)
    end subroutine
end module binary_stream_io
