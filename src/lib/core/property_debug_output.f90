! Reset property diagnostics and open formatted debug output when requested.
module property_debug_output
    use input_error_handling, only: flush_answer_prompt
    implicit none (type, external)

    ! Module interface
    private
    public :: configure_property_debug_output
contains

    subroutine configure_property_debug_output(application_name, default_file_path, &
        prompt_unit, debug_unit)
        use, intrinsic :: iso_fortran_env, only: error_unit, output_unit
        ! Module dependencies
        use debug_output_settings, only: angular_debug_flags, general_debug_flags, rmcdhf_debug_flags
        use calculation_input_defaults, only: nondefault_options_flag
        use yes_no_input, only: read_yes_no
        implicit none (type, external)

        character(*), intent(in) :: application_name, default_file_path
        integer, intent(in) :: prompt_unit
        integer, intent(inout) :: debug_unit

        ! Local declarations
        integer :: open_status
        character(256) :: open_message
        logical :: reply_yes
        character(256) :: debug_file_path
        ! Clear all shared debug flags even when the caller uses default settings.
        angular_debug_flags = .false.
        general_debug_flags = .false.
        rmcdhf_debug_flags = .false.
        if (nondefault_options_flag == 0) return

        write (prompt_unit, *) "Generate debug printout?"
        reply_yes = read_yes_no()
        if (reply_yes) then
            write (prompt_unit, *) "File  "//default_file_path//"  will be created as the"
            write (prompt_unit, *) " "//application_name//" DeBuG Printout File; enter another"
            write (prompt_unit, *) " file name if this is not acceptable;"
            write (prompt_unit, *) " null otherwise:"
            call flush_answer_prompt()
            read (*, "(A)") debug_file_path
            write (output_unit, "(a)") ""
            if (len_trim(debug_file_path) == 0) debug_file_path = default_file_path
            do
                open (newunit=debug_unit, file=debug_file_path, form="formatted", status="unknown", &
                    position="rewind", iostat=open_status, iomsg=open_message)
                if (open_status == 0) exit
                write (error_unit, "(a)") trim(open_message)
                do
                    write (prompt_unit, *) "Enter a name for the "//application_name//" DeBuG Printout"
                    write (prompt_unit, *) " file that is to be created:"
                    call flush_answer_prompt()
                    read (*, "(A)") debug_file_path
                    write (output_unit, "(a)") ""
                    if (len_trim(debug_file_path) /= 0) exit
                end do
            end do
            ! General diagnostics cover machine and physical constants.
            write (prompt_unit, *) " Print out the machine constants used?"
            reply_yes = read_yes_no()
            if (reply_yes) general_debug_flags(1) = .true.
            write (prompt_unit, *) " Print out the physical constants used?"
            reply_yes = read_yes_no()
            if (reply_yes) general_debug_flags(2) = .true.
            ! Radial diagnostics cover the grid, nuclear potential and orbital loading.
            write (prompt_unit, *) " Printout from radial modules?"
            reply_yes = read_yes_no()
            if (reply_yes) then
                write (prompt_unit, *) " Printout from RADGRD?"
                reply_yes = read_yes_no()
                if (reply_yes) rmcdhf_debug_flags(1) = .true.
                write (prompt_unit, *) " Printout from NUCPOT?"
                reply_yes = read_yes_no()
                if (reply_yes) rmcdhf_debug_flags(2) = .true.
                write (prompt_unit, *) " Printout from LODRWF?"
                reply_yes = read_yes_no()
                if (reply_yes) rmcdhf_debug_flags(3) = .true.
            end if
            ! Angular diagnostics cover CSF loading and two-electron V coefficients.
            write (prompt_unit, *) " Printout from angular modules?"
            reply_yes = read_yes_no()
            if (reply_yes) then
                write (prompt_unit, *) " Printout from LODCSL?"
                reply_yes = read_yes_no()
                if (reply_yes) angular_debug_flags(1) = .true.
                write (prompt_unit, *) " Print out V coefficients?"
                reply_yes = read_yes_no()
                if (reply_yes) angular_debug_flags(2) = .true.
            end if
        end if
        return
    end subroutine configure_property_debug_output
end module property_debug_output
