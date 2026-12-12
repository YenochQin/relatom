! Open the selected summary at its first record, prompting again if the file cannot be opened.
module open_summary_file_interface
    use terminal_output, only: write_line
    use input_error_handling, only: flush_answer_prompt
    implicit none (type, external)

    ! Module interface
    private
    public :: open_summary_file
contains

    subroutine open_summary_file(default_summary_path)
        ! Module dependencies
        use calculation_file_units, only: summary_output_unit
        use, intrinsic :: iso_fortran_env, only: error_unit, output_unit
        implicit none (type, external)

        ! Arguments
        character(len=*), intent(in) :: default_summary_path

        ! Local declarations
        integer :: open_status
        character(256) :: open_message
        character :: summary_file_path*256
        call write_line(output_unit, "Summary file ["//default_summary_path//"]:")
        call flush_answer_prompt()
        read (*, "(A)") summary_file_path
        write (output_unit, "(a)") ""
        if (len_trim(summary_file_path) == 0) summary_file_path = default_summary_path
        do
            open (newunit=summary_output_unit, file=summary_file_path, form="formatted", status="unknown", &
                position="rewind", iostat=open_status, iomsg=open_message)
            if (open_status == 0) exit
            write (error_unit, "(a)") trim(open_message)
            do
                write (output_unit, "(A)") "Enter a new summary file name:"
                call flush_answer_prompt()
                read (*, "(A)") summary_file_path
                write (output_unit, "(a)") ""
                if (len_trim(summary_file_path) > 0) exit
            end do
        end do
        return
    end subroutine open_summary_file
end module open_summary_file_interface
