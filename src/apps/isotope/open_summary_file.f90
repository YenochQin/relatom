module open_summary_file_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: open_summary_file
contains

    ! Open the formatted isotopic-shift report.
    subroutine open_summary_file(state_name, mixing_file_kind)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: error_unit
        use calculation_state_files, only: isotope_shift_report_path
        use calculation_file_units, only: summary_output_unit
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: mixing_file_kind
        character(*), intent(in) :: state_name

        ! Local declarations
        integer :: open_status
        character(:), allocatable :: report_path

        report_path = isotope_shift_report_path(state_name, mixing_file_kind == 0)
        open (newunit=summary_output_unit, file=report_path, form="formatted", status="unknown", &
            position="rewind", iostat=open_status)
        if (open_status /= 0) then
            write (error_unit, *) "Error when opening", report_path
            stop
        end if
        return
    end subroutine open_summary_file
end module open_summary_file_interface
