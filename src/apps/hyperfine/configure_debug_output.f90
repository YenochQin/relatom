! Set diagnostic output options for the calculation.
module configure_debug_output_interface
    use terminal_output, only: write_line
    use input_error_handling, only: flush_answer_prompt
    implicit none (type, external)

    ! Module interface
    private
    public :: configure_debug_output
contains

    subroutine configure_debug_output(default_debug_path)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
        use debug_output_settings, only: angular_debug_unit
        use debug_output_settings, only: angular_debug_flags, general_debug_flags, rmcdhf_debug_flags
        use calculation_input_defaults, only: nondefault_options_flag
        use yes_no_input, only: read_yes_no
        implicit none (type, external)

        ! Arguments
        character(*), intent(in) :: default_debug_path

        ! Local declarations
        integer   :: open_status
        character(256) :: open_message
        logical   :: prompt_answer
        logical :: enable_debug_output
        logical :: enable_radial_output
        logical :: enable_angular_output
        character :: debug_file_path*256
        ! Initialize the diagnostic output flags.
        angular_debug_flags = .false.
        general_debug_flags = .false.
        rmcdhf_debug_flags = .false.
        if (nondefault_options_flag == 0) return

        enable_debug_output = read_yes_no("Generate debug printout? (y/n)")
        if (enable_debug_output) then
            ! Open the formatted diagnostic file.
            call write_line(output_unit, "Debug file: "//default_debug_path)
            write (output_unit, *) "Enter another"
            write (output_unit, *) " file name if this is not acceptable;"
            write (output_unit, *) " null otherwise:"
            call flush_answer_prompt()
            read (*, "(A)") debug_file_path
            write (output_unit, "(a)") ""
            if (len_trim(debug_file_path) == 0) debug_file_path = default_debug_path
            do
                open (newunit=angular_debug_unit, file=debug_file_path, form="formatted", status="unknown", &
                    position="rewind", iostat=open_status, iomsg=open_message)
                if (open_status == 0) exit
                write (error_unit, "(a)") trim(open_message)
                do
                    write (output_unit, *) "Enter a name for the debug printout"
                    write (output_unit, *) " file that is to be created:"
                    call flush_answer_prompt()
                    read (*, "(A)") debug_file_path
                    write (output_unit, "(a)") ""
                    if (len_trim(debug_file_path) /= 0) exit
                end do
            end do
            ! Read the general output options.
            prompt_answer = read_yes_no("Print out the machine constants used? (y/n)")
            if (prompt_answer) general_debug_flags(1) = .true.
            prompt_answer = read_yes_no("Print out the physical constants used? (y/n)")
            if (prompt_answer) general_debug_flags(2) = .true.
            ! Set options for radial modules
            enable_radial_output = read_yes_no("Printout from radial modules? (y/n)")
            if (enable_radial_output) then
                prompt_answer = read_yes_no("Printout from RADGRD? (y/n)")
                if (prompt_answer) rmcdhf_debug_flags(1) = .true.
                prompt_answer = read_yes_no("Printout from NUCPOT? (y/n)")
                if (prompt_answer) rmcdhf_debug_flags(2) = .true.
                prompt_answer = read_yes_no("Printout from LODRWF? (y/n)")
                if (prompt_answer) rmcdhf_debug_flags(3) = .true.
            end if
            ! Set options for angular modules
            enable_angular_output = read_yes_no("Printout from angular modules? (y/n)")
            if (enable_angular_output) then
                prompt_answer = read_yes_no("Printout from LODCSL? (y/n)")
                if (prompt_answer) angular_debug_flags(1) = .true.
                prompt_answer = read_yes_no("Print out T coefficients? (y/n)")
                if (prompt_answer) angular_debug_flags(2) = .true.
            end if
        end if
        return
    end subroutine configure_debug_output
end module configure_debug_output_interface
