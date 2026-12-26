! Format evaluator report values. Finite reals keep 17 significant digits, which
! round-trips binary64. Missing or nonfinite values become JSON null or empty CSV fields.
module quality_report_format
    use, intrinsic :: iso_fortran_env, only: int32, int64, real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none (type, external)

    private
    public :: real_text, integer_text, json_real, json_integer, json_string, json_logical, csv_real, csv_text
    public :: json_document, json_start, json_member, json_open, json_close

    ! Build an indented JSON document. Keys are empty for array elements.
    type :: json_document
        character(:), allocatable :: text
        integer :: depth = 0
        logical :: needs_comma(0:15) = .false.
    end type

    interface integer_text
        module procedure integer_text_int32, integer_text_int64
    end interface

    interface json_integer
        module procedure json_integer_int32, json_integer_int64
    end interface
contains
    ! Return a finite value in scientific notation. Nonfinite values give an empty string.
    function real_text(value) result(text)
        real(real64), intent(in) :: value
        character(:), allocatable :: text
        character(32) :: buffer

        text = ""
        if (.not. ieee_is_finite(value)) return
        write(buffer, "(es24.16e3)") value
        text = trim(adjustl(buffer))
    end function real_text

    function integer_text_int32(value) result(text)
        integer(int32), intent(in) :: value
        character(:), allocatable :: text
        character(16) :: buffer

        write(buffer, "(i0)") value
        text = trim(buffer)
    end function integer_text_int32

    function integer_text_int64(value) result(text)
        integer(int64), intent(in) :: value
        character(:), allocatable :: text
        character(24) :: buffer

        write(buffer, "(i0)") value
        text = trim(buffer)
    end function integer_text_int64

    function json_real(value) result(text)
        real(real64), intent(in) :: value
        character(:), allocatable :: text

        if (ieee_is_finite(value)) then
            text = real_text(value)
        else
            text = "null"
        end if
    end function json_real

    ! A negative value marks an unavailable count or index.
    function json_integer_int32(value) result(text)
        integer(int32), intent(in) :: value
        character(:), allocatable :: text

        if (value < 0) then
            text = "null"
        else
            text = integer_text(value)
        end if
    end function json_integer_int32

    function json_integer_int64(value) result(text)
        integer(int64), intent(in) :: value
        character(:), allocatable :: text

        if (value < 0) then
            text = "null"
        else
            text = integer_text(value)
        end if
    end function json_integer_int64

    function json_logical(value) result(text)
        logical, intent(in) :: value
        character(:), allocatable :: text

        if (value) then
            text = "true"
        else
            text = "false"
        end if
    end function json_logical

    ! Quote text for JSON. Bytes at or above 128 pass through unchanged.
    function json_string(value) result(text)
        character(*), intent(in) :: value
        character(:), allocatable :: text
        character, parameter :: backslash = achar(92)
        character(6) :: escape
        integer :: character_index, code

        text = '"'
        do character_index = 1, len(value)
            code = iachar(value(character_index:character_index))
            if (value(character_index:character_index) == '"' .or. value(character_index:character_index) == backslash) then
                text = text//backslash//value(character_index:character_index)
            else if (code == 10) then
                text = text//backslash//"n"
            else if (code == 9) then
                text = text//backslash//"t"
            else if (code < 32 .or. code == 127) then
                write(escape, "(a,z4.4)") backslash//"u", code
                text = text//escape
            else
                text = text//value(character_index:character_index)
            end if
        end do
        text = text//'"'
    end function json_string

    function csv_real(value) result(text)
        real(real64), intent(in) :: value
        character(:), allocatable :: text

        text = real_text(value)
    end function csv_real

    ! Quote a CSV field only when it contains a separator, quote or line break.
    function csv_text(value) result(text)
        character(*), intent(in) :: value
        character(:), allocatable :: text
        integer :: character_index

        if (scan(value, ',"'//achar(10)//achar(13)) == 0) then
            text = value
            return
        end if
        text = '"'
        do character_index = 1, len(value)
            if (value(character_index:character_index) == '"') then
                text = text//'""'
            else
                text = text//value(character_index:character_index)
            end if
        end do
        text = text//'"'
    end function csv_text

    subroutine json_start(document)
        type(json_document), intent(out) :: document

        document%text = "{"
        document%depth = 1
    end subroutine json_start

    ! Add a member whose value is already JSON text.
    subroutine json_member(document, key, value)
        type(json_document), intent(inout) :: document
        character(*), intent(in) :: key, value

        call json_prefix(document, key)
        document%text = document%text//value
    end subroutine json_member

    subroutine json_open(document, key, bracket)
        type(json_document), intent(inout) :: document
        character(*), intent(in) :: key, bracket

        call json_prefix(document, key)
        document%text = document%text//bracket
        document%depth = document%depth + 1
        document%needs_comma(document%depth) = .false.
    end subroutine json_open

    subroutine json_close(document, bracket)
        type(json_document), intent(inout) :: document
        character(*), intent(in) :: bracket

        document%depth = document%depth - 1
        document%text = document%text//new_line("a")//repeat("  ", document%depth)//bracket
    end subroutine json_close

    subroutine json_prefix(document, key)
        type(json_document), intent(inout) :: document
        character(*), intent(in) :: key

        if (document%needs_comma(document%depth)) document%text = document%text//","
        document%needs_comma(document%depth) = .true.
        document%text = document%text//new_line("a")//repeat("  ", document%depth)
        if (len(key) > 0) document%text = document%text//json_string(key)//": "
    end subroutine json_prefix
end module quality_report_format
