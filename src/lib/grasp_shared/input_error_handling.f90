! Reports input failures and invokes the caller's abort handler when provided.
module input_error_handling
    ! Module dependencies
    use grasp_parameters, only: max_path_length
    use, intrinsic :: iso_fortran_env, only: input_unit, error_unit, output_unit, iostat_end
    implicit none (type, external)

    ! Module interface
    private
    public :: fail_input_io, fail_input_answer, abort_input
    public :: flush_answer_prompt, read_input_record, read_path_answer, check_path_length

    ! Procedure interfaces
    abstract interface
        subroutine abort_input()
            implicit none (type, external)
        end subroutine abort_input
    end interface

contains

    subroutine flush_answer_prompt()
        flush(output_unit)
        flush(error_unit)
    end subroutine flush_answer_prompt

    ! Read through the record boundary, including a final record without a newline.
    subroutine read_input_record(unit, record, status, message)
        integer, intent(in) :: unit
        character(:), allocatable, intent(out) :: record
        integer, intent(out) :: status
        character(*), intent(out) :: message
        character(256) :: chunk
        integer :: count

        record = ""
        do
            read(unit, "(a)", advance="no", size=count, iostat=status, iomsg=message) chunk
            if (count > 0) record = record//chunk(:count)
            if (status /= 0) exit
        end do
        if (is_iostat_eor(status)) status = 0
    end subroutine read_input_record

    subroutine check_path_length(source, actual, capacity, abort_handler)
        character(*), intent(in) :: source
        integer, intent(in) :: actual, capacity
        procedure(abort_input), optional :: abort_handler

        if (actual <= capacity) return
        write(error_unit, "(2a,i0,a,i0,a)") source, " path is too long: ", actual, " bytes, capacity ", capacity, " bytes"
        flush(error_unit)
        if (present(abort_handler)) call abort_handler()
        error stop 1
    end subroutine check_path_length

    ! Check the user's answer before substituting a possibly longer generated default.
    subroutine read_path_answer(path, source, abort_handler)
        character(:), allocatable, intent(out) :: path
        character(*), intent(in) :: source
        procedure(abort_input), optional :: abort_handler
        character(256) :: message
        integer :: status

        call flush_answer_prompt()
        call read_input_record(input_unit, path, status, message)
        if (status /= 0 .and. .not. (is_iostat_end(status) .and. len(path) > 0)) &
            call fail_input_answer(status, source, abort_handler)
        write(output_unit, "(a)") ""
        call check_path_length(source, len_trim(path), max_path_length, abort_handler)
    end subroutine read_path_answer

    subroutine fail_input_answer(status, question, abort_handler)
        integer, intent(in) :: status
        character(*), intent(in) :: question
        procedure(abort_input), optional :: abort_handler

        select case (status)
        case (iostat_end)
            write(error_unit, "(a)") "Error [Input] Unexpected end of input while reading "//trim(question)
        case (0)
            write(error_unit, "(a)") "Error [Input] No valid answer for "//trim(question)
        case default
            write(error_unit, "(a,i0,a)") "Error [Input] Could not read "//trim(question)//" (iostat=", status, ")"
        end select
        flush(error_unit)
        if (present(abort_handler)) call abort_handler()
        error stop 1
    end subroutine fail_input_answer

    subroutine fail_input_io(status, unit, context, abort_handler)
        ! Arguments
        integer, intent(in) :: status, unit
        character(*), intent(in) :: context
        procedure(abort_input), optional :: abort_handler

        ! Local declarations
        integer :: inquiry_status
        logical :: unit_is_open, unit_has_name
        character(:), allocatable :: input_file_path

        ! A zero status identifies a caller-reported validation failure.
        if (status == 0) then
            write(error_unit, "(a,a,a,i0,a)") "Error [Input] Input I/O failure: ", trim(context), &
                "; unit=", unit, "; input validation failure"
        else
            write(error_unit, "(a,a,a,i0,a,i0)") "Error [Input] Input I/O failure: ", trim(context), &
                "; unit=", unit, "; iostat=", status
        end if
        ! A failed OPEN has no unit to inquire about.
        if (unit /= -1) then
            ! INQUIRE pads or truncates NAME without reporting the required length.
            allocate(character(max_path_length) :: input_file_path)
            do
                inquire(unit=unit, opened=unit_is_open, named=unit_has_name, name=input_file_path, iostat=inquiry_status)
                if (inquiry_status /= 0) exit
                if (.not. unit_is_open) exit
                if (.not. unit_has_name) exit
                if (len_trim(input_file_path) < len(input_file_path)) exit
                input_file_path = input_file_path//input_file_path
            end do
            if (inquiry_status == 0) then
                if (unit_is_open) then
                    if (unit_has_name) write(error_unit, "(a,a)") "Input file: ", trim(input_file_path)
                end if
            end if
        end if
        flush(error_unit)
        if (present(abort_handler)) call abort_handler()
        error stop 1
    end subroutine fail_input_io

end module input_error_handling
