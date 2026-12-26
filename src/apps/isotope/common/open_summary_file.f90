module open_summary_file_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: open_summary_file
contains

    ! Open the formatted isotopic-shift report.
    subroutine open_summary_file(state_name, mixing_file_kind)
        ! Module dependencies
        use input_error_handling, only: open_required_file
        use calculation_state_files, only: isotope_shift_report_path
        use calculation_file_units, only: summary_output_unit
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: mixing_file_kind
        character(*), intent(in) :: state_name

        ! Local declarations
        character(:), allocatable :: report_path

        report_path = isotope_shift_report_path(state_name, mixing_file_kind == 0)
        call open_required_file(summary_output_unit, report_path, &
            action="write", status="unknown", position="rewind")
        return
    end subroutine open_summary_file
end module open_summary_file_interface
