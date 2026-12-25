module angular_cache_encoding
    use, intrinsic :: iso_fortran_env, only: int8, int32, int64, real64, file_storage_size
    use, intrinsic :: ieee_arithmetic, only: ieee_support_datatype
    implicit none (type, external)
    private
    public :: require_angular_cache_encoding
contains
    subroutine require_angular_cache_encoding()
        if (file_storage_size /= 8 .or. storage_size('a') /= 8 .or. kind(0) /= int32 .or. &
            .not. ieee_support_datatype(0.0_real64) .or. &
            any(transfer(1_int32, [0_int8]) /= [1,0,0,0]) .or. &
            any(transfer(1_int64, [0_int8]) /= [1,0,0,0,0,0,0,0]) .or. &
            any(transfer(1.0_real64, [0_int8]) /= [0,0,0,0,0,0,-16,63])) &
            error stop "Angular cache requires little-endian int32, int64 and IEEE binary64"
    end subroutine require_angular_cache_encoding
end module angular_cache_encoding
