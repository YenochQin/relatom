! Read a case-insensitive yes/no response, prompting again for other characters.
module yes_no_input
    use terminal_output, only: write_line
    use input_error_handling, only: abort_input, fail_input_answer, flush_answer_prompt
    implicit none (type, external)

    ! Module interface
    private
    public :: read_yes_no
contains
    logical function read_yes_no (question, abort_handler)
        use, intrinsic :: iso_fortran_env, only: error_unit, input_unit, output_unit
        character(*), optional, intent(in) :: question
        procedure(abort_input), optional :: abort_handler

        ! Local declarations
        character (len = 1) :: response_character
        integer :: read_status

        do
            if (present(question)) call write_line(output_unit, question)
            ! Some callers write a multi-line question before entering this reader.
            call flush_answer_prompt()
            read (input_unit, "(a)", iostat=read_status) response_character
            if (read_status /= 0) then
                if (present(question)) call fail_input_answer(read_status, question, abort_handler)
                call fail_input_answer(read_status, "a yes/no answer", abort_handler)
            end if
            write (output_unit, "(a)") ""
            select case (response_character)
            case ("y", "Y")
                read_yes_no = .true.
                return
            case ("n", "N")
                read_yes_no = .false.
                return
            case default
                write (error_unit, "(2x,a)") "Enter y or n."
            end select
        end do
    end function read_yes_no
end module yes_no_input
