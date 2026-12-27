! The format owns field order. All binary I/O below uses octets, even with -fconvert.
module binary_stream_codec
    use, intrinsic :: iso_fortran_env, only: int8, int32, int64, real64, file_storage_size
    use, intrinsic :: ieee_arithmetic, only: ieee_support_datatype
    use memory_budget, only: add_bytes => checked_add, checked_product, aligned_size
    implicit none (type, external)
    private
    public :: little_endian, supported_encoding, checked_add, checked_mul, checked_align8
    public :: put_i32, put_i64, put_f64, get_i32, get_i64, get_f64, reverse_words, read_i32_at
    public :: stream_error, set_stream_error, check_native_input

    logical, parameter :: little_endian = all(transfer(1_int32,[0_int8]) == [1,0,0,0])
    type :: stream_error
        integer :: code = 0, io_status = 0
        character(:), allocatable :: operation, path, message
    end type
contains
    subroutine set_stream_error(error, operation, path, message, status)
        type(stream_error), intent(inout) :: error
        character(*), intent(in) :: operation, path, message
        integer, optional, intent(in) :: status
        if (error%code /= 0) return
        error%code = 1
        if (present(status)) then
            error%io_status = status
            if (status /= 0) error%code = status
        end if
        error%operation = operation
        error%path = path
        error%message = trim(message)
    end subroutine

    logical function supported_encoding()
        integer(int8) :: word(8), expected(8)
        supported_encoding = .false.
        if (file_storage_size /= 8 .or. storage_size('a') /= 8 .or. storage_size(0_int8) /= 8 .or. &
            storage_size(0_int32) /= 32 .or. storage_size(0_int64) /= 64 .or. storage_size(0.0_real64) /= 64) return
        if (.not. ieee_support_datatype(0.0_real64)) return
        if (.not.little_endian .and. any(transfer(1_int32,[0_int8]) /= [0,0,0,1])) return
        word = transfer(1_int64,word)
        if (.not.little_endian) word = word(8:1:-1)
        if (any(word /= [1,0,0,0,0,0,0,0])) return
        word = transfer(1.0_real64,word)
        expected = [integer(int8) :: 0,0,0,0,0,0,-16,63]
        if (.not.little_endian) word = word(8:1:-1)
        supported_encoding = all(word == expected)
    end function

    ! Native readers check the actual unit, not an environment variable. Compare
    ! the first non-palindromic word as bytes and as a number, then rewind.
    subroutine check_native_input(unit, error)
        integer, intent(in) :: unit
        type(stream_error), intent(inout) :: error
        integer(int8) :: raw(4)
        integer(int32) :: value
        integer :: status
        character(512) :: msg
        if (error%code /= 0) return
        if (.not.little_endian .or. kind(0) /= int32 .or. .not.supported_encoding()) then
            call set_stream_error(error,"Check encoding","stream","Native input requires little-endian int32 and IEEE binary64")
            return
        end if
        read(unit,pos=1,iostat=status,iomsg=msg) raw
        if (status == 0) read(unit,pos=1,iostat=status,iomsg=msg) value
        if (status == 0) then
            if (value /= transfer(raw,0_int32)) call set_stream_error(error,"Check encoding","stream", &
                "Native stream I/O requires little-endian input. Disable runtime byte swapping.")
        end if
        ! Empty/truncated files are handled as such by the format's own probe.
        rewind(unit,iostat=status,iomsg=msg)
        if (status /= 0) call set_stream_error(error,"Rewind","stream",msg,status)
    end subroutine

    subroutine reverse_words(bytes, width)
        integer(int8), intent(inout) :: bytes(:)
        integer, intent(in) :: width
        integer :: i
        do i=1,size(bytes),width
            bytes(i:i+width-1) = bytes(i+width-1:i:-1)
        end do
    end subroutine

    subroutine read_i32_at(unit,offset,values,status,message)
        integer, intent(in) :: unit
        integer(int64), intent(in) :: offset
        integer(int32), intent(out) :: values(:)
        integer, intent(out) :: status
        character(*), intent(out) :: message
        integer(int8) :: bytes(16384)
        integer(int64) :: first
        integer :: n
        status = 0
        do first=1,size(values,kind=int64),size(bytes)/4
            n = int(min(size(values,kind=int64)-first+1,size(bytes,kind=int64)/4))
            read(unit,pos=offset+4_int64*(first-1)+1,iostat=status,iomsg=message) bytes(:4*n)
            if (status /= 0) return
            if (.not.little_endian) call reverse_words(bytes(:4*n),4)
            values(first:first+n-1) = transfer(bytes(:4*n),[0_int32])
        end do
    end subroutine

    ! ---- checked nonnegative int64 arithmetic ----

    ! Keep the sparse protocol's single invalid-offset sentinel.
    pure integer(int64) function checked_add(a,b) result(value)
        integer(int64), intent(in) :: a,b
        value = max(-1_int64,add_bytes(a,b))
    end function

    pure integer(int64) function checked_mul(a,b) result(value)
        integer(int64), intent(in) :: a,b
        value = max(-1_int64,checked_product(a,b))
    end function

    pure integer(int64) function checked_align8(value) result(aligned)
        integer(int64), intent(in) :: value
        aligned = max(-1_int64,aligned_size(value,8_int64))
    end function

    ! ---- little-endian byte helpers ----

    pure function put_i32(value) result(bytes)
        integer(int32), intent(in) :: value
        character(len=4) :: bytes
        integer :: index
        do index = 1, 4
            bytes(index:index) = achar(int(iand(ishft(value, -8*(index-1)), 255_int32), int32))
        end do
    end function put_i32

    pure function put_i64(value) result(bytes)
        integer(int64), intent(in) :: value
        character(len=8) :: bytes
        integer :: index
        do index = 1, 8
            bytes(index:index) = achar(int(iand(ishft(value, -8*(index-1)), 255_int64), int32))
        end do
    end function put_i64

    pure function put_f64(value) result(bytes)
        real(real64), intent(in) :: value
        character(len=8) :: bytes
        bytes = put_i64(transfer(value, 0_int64))
    end function put_f64

    pure integer(int32) function get_i32(bytes, offset) result(value)
        character(*), intent(in) :: bytes
        integer, intent(in) :: offset
        integer :: index
        value = 0_int32
        do index = 4, 1, -1
            value = ior(ishft(value, 8), int(iachar(bytes(offset+index-1:offset+index-1)), int32))
        end do
    end function get_i32

    pure integer(int64) function get_i64(bytes, offset) result(value)
        character(*), intent(in) :: bytes
        integer, intent(in) :: offset
        integer :: index
        value = 0_int64
        do index = 8, 1, -1
            value = ior(ishft(value, 8), int(iachar(bytes(offset+index-1:offset+index-1)), int64))
        end do
    end function get_i64

    pure real(real64) function get_f64(bytes, offset) result(value)
        character(*), intent(in) :: bytes
        integer, intent(in) :: offset
        value = transfer(get_i64(bytes, offset), 0.0_real64)
    end function get_f64

end module binary_stream_codec
