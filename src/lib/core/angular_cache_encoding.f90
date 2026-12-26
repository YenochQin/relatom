! Shared checks for application readers using native Fortran numerics.
module angular_cache_encoding
    use, intrinsic :: iso_fortran_env, only: int32
    use binary_stream_codec, only: supported_encoding, little_endian, check_native_input, stream_error
    use input_error_handling, only: fail_file_io
    implicit none (type, external)
    private
    public :: require_angular_cache_encoding
contains
    subroutine require_angular_cache_encoding(unit)
        integer, optional, intent(in) :: unit
        type(stream_error) :: error
        if (kind(0) /= int32 .or. .not.little_endian .or. .not.supported_encoding()) &
            call fail_file_io("Angular cache encoding",1,"Requires little-endian int32, int64 and IEEE binary64")
        if (.not.present(unit)) return
        call check_native_input(unit,error)
        if (error%code /= 0) call fail_file_io(error%operation,error%code,error%message)
    end subroutine
end module angular_cache_encoding
