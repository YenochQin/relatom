module rmcdhf_summary_file
    implicit none (type, external)

    ! Module interface
    private
    public :: open_summary_file
contains

    subroutine open_summary_file(file_path)
        ! Module dependencies
        use calculation_file_units, only: summary_output_unit
        use input_error_handling, only: open_required_file
        implicit none (type, external)

        ! Arguments
        character, intent(in) :: file_path*(*)

        ! Local declarations

        call open_required_file(summary_output_unit, file_path, &
            action="write", status="unknown", position="rewind")

        return
    end subroutine open_summary_file
end module rmcdhf_summary_file
