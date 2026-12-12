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
        use debug_output_settings, only: angular_debug_unit
        use debug_output_settings, only: angular_debug_flags, general_debug_flags, rmcdhf_debug_flags
        use calculation_input_defaults, only: nondefault_options_flag
        use, intrinsic :: iso_fortran_env, only: error_unit, output_unit
        use yes_no_input, only: read_yes_no
        implicit none (type, external)

        ! Arguments
        character(len=*), intent(in) :: default_debug_path

        ! Local declarations
        integer :: open_status
        character(256) :: open_message
        logical :: enable_debug_option
        character :: debug_file_path*256
        angular_debug_flags = .false.
        general_debug_flags = .false.
        rmcdhf_debug_flags = .false.
        if (nondefault_options_flag == 0) return

        enable_debug_option = read_yes_no("Write a debug file? (y/n)")
        if (enable_debug_option) then
            call write_line(output_unit, "Debug file ["//default_debug_path//"]:")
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
                    write (output_unit, "(A)") "Enter a new debug file name:"
                    call flush_answer_prompt()
                    read (*, "(A)") debug_file_path
                    write (output_unit, "(a)") ""
                    if (len_trim(debug_file_path) > 0) exit
                end do
            end do
            enable_debug_option = read_yes_no("Print out the machine constants used? (y/n)")
            if (enable_debug_option) general_debug_flags(1) = .true.
            enable_debug_option = read_yes_no("Print out the physical constants used? (y/n)")
            if (enable_debug_option) general_debug_flags(2) = .true.
            enable_debug_option = read_yes_no("Printout from RADGRD? (y/n)")
            if (enable_debug_option) rmcdhf_debug_flags(1) = .true.
            enable_debug_option = read_yes_no("Printout from NUCPOT? (y/n)")
            if (enable_debug_option) rmcdhf_debug_flags(2) = .true.
            enable_debug_option = read_yes_no("Printout from TFPOT? (y/n)")
            if (enable_debug_option) rmcdhf_debug_flags(26) = .true.
            enable_debug_option = read_yes_no("Printout from LODCSL? (y/n)")
            if (enable_debug_option) angular_debug_flags(1) = .true.
        end if
        return
    end subroutine configure_debug_output
end module configure_debug_output_interface
