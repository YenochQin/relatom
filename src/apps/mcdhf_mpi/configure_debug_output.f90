! Set diagnostic output options for the calculation.
module configure_debug_output_interface
    use input_error_handling, only: flush_answer_prompt
    implicit none (type, external)

    ! Module interface
    private
    public :: configure_debug_output
contains

    subroutine configure_debug_output(debug_file_path)
        ! Module dependencies
        use debug_output_settings, only: angular_debug_unit
        use debug_output_settings, only: angular_debug_flags, general_debug_flags, rmcdhf_debug_flags
        use calculation_input_defaults, only: nondefault_options_flag
        use, intrinsic :: iso_fortran_env, only: error_unit, output_unit
        use yes_no_input, only: read_yes_no
        use mpi_io_errors, only: terminal_abort => abort_input_mpi
        implicit none (type, external)

        ! Arguments
        character(len=*) , intent(in) :: debug_file_path

        ! Local declarations
        integer :: debug_path_length, specified_path_length, open_status
        character(256) :: open_message
        character(len = len (debug_file_path)) :: file_path
        ! Initialize the diagnostic output flags.
        ! These serve as the default settings.
        angular_debug_flags = .false.
        general_debug_flags = .false.

        rmcdhf_debug_flags = .false.
        if (nondefault_options_flag == 0) return

        ! Even in non-default, the user can choose not to have debug
        ! print-out

        if (.not.read_yes_no("Generate debug output?  (y/n)", abort_handler=terminal_abort)) return

        debug_path_length = len_trim(debug_file_path)

        write (output_unit, *) "File  ", debug_file_path(1:debug_path_length), &
            "  will be                           created as the RSCF92 DeBuG Printout&
            & File;"
        write (output_unit, *) "enter another file name if this is not", &
            " acceptable; null otherwise:"
        do
            call flush_answer_prompt()
            read (*, "(A)") file_path
            write (output_unit, "(a)") ""

            file_path = adjustl(file_path)
            specified_path_length = len_trim(file_path)
            if (specified_path_length == 0) then
                file_path = debug_file_path
            else if (specified_path_length > debug_path_length) then
                write (error_unit,*) "File name too long, (> ", debug_path_length, "); redo..."
                cycle
            end if

            open (newunit=angular_debug_unit, file=file_path, form="formatted", status="unknown", &
                position="rewind", iostat=open_status, iomsg=open_message)
            if (open_status /= 0) then
                write (error_unit, "(a)") trim(open_message)
            else
                exit
            end if
        end do
        ! Read the general output options.
        general_debug_flags(1) = read_yes_no("Print out the machine constants used? (y/n)", abort_handler=terminal_abort)
        general_debug_flags(2) = read_yes_no("Print out the physical constants used? (y/n)", abort_handler=terminal_abort)
        general_debug_flags(3) = read_yes_no("Printout from FNDBLK? (y/n)", abort_handler=terminal_abort)
        general_debug_flags(4) = read_yes_no("Print out the Hamiltonian matrix? (y/n)", abort_handler=terminal_abort)
        general_debug_flags(5) = read_yes_no("Print out the eigenvectors? (y/n)", abort_handler=terminal_abort)
        ! Set options for printout from radial modules
        rmcdhf_debug_flags(1) = read_yes_no("Printout from RADGRD? (y/n)", abort_handler=terminal_abort)
        rmcdhf_debug_flags(2) = read_yes_no("Printout from NUCPOT? (y/n)", abort_handler=terminal_abort)
        rmcdhf_debug_flags(3) = read_yes_no("Printout from LODRWF? (y/n)", abort_handler=terminal_abort)
        rmcdhf_debug_flags(4) = read_yes_no("Print out I(ab) integrals? (y/n)", abort_handler=terminal_abort)
        rmcdhf_debug_flags(10) = read_yes_no("Print out Slater integrals? (y/n)", abort_handler=terminal_abort)
        write (output_unit, *) "Make summary printout on progress", &
            " of each iteration in SOLVE?"
        rmcdhf_debug_flags(22) = read_yes_no(abort_handler=terminal_abort)
        write (output_unit, *) "Tabulate and make printer plots", &
            " of subshell radial functions on", " each iteration in SOLVE?"
        rmcdhf_debug_flags(23) = read_yes_no(abort_handler=terminal_abort)
        write (output_unit, *) "Tabulate and make printer plots", &
            " of subshell radial functions", " after each SCF cycle?"
        rmcdhf_debug_flags(24) = read_yes_no(abort_handler=terminal_abort)
        write (output_unit, *) "Tabulate and make printer plots", &
            " of subshell radial functions on", " convergence?"
        rmcdhf_debug_flags(25) = read_yes_no(abort_handler=terminal_abort)
        write (output_unit, *) "List compositions of exchange", " potentials?"
        rmcdhf_debug_flags(27) = read_yes_no(abort_handler=terminal_abort)
        write (output_unit, *) "Tabulate and make printer plots", &
            " of exchange potentials?"
        rmcdhf_debug_flags(28) = read_yes_no(abort_handler=terminal_abort)
        write (output_unit, *) "List compositions of direct", " potentials?"
        rmcdhf_debug_flags(29) = read_yes_no(abort_handler=terminal_abort)
        write (output_unit, *) "Tabulate and make printer plots", &
            " of direct potentials?"
        rmcdhf_debug_flags(30) = read_yes_no(abort_handler=terminal_abort)
        ! Set options for printout of angular coefficients
        angular_debug_flags(1) = read_yes_no("Printout from LODCSL? (y/n)", abort_handler=terminal_abort)
        angular_debug_flags(2) = read_yes_no("Print out T coefficients? (y/n)", abort_handler=terminal_abort)
        angular_debug_flags(3) = read_yes_no("Print out V coefficients? (y/n)", abort_handler=terminal_abort)

        return
    end subroutine configure_debug_output
end module configure_debug_output_interface
