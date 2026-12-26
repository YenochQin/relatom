module open_summary_file_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: open_summary_file
    integer, public :: hyperfine_output_unit
contains

    ! Open the formatted hyperfine result files.
    subroutine open_summary_file(state_name, mixing_file_kind)
        ! Module dependencies
        use input_error_handling, only: open_required_file
        use calculation_file_units, only: summary_output_unit
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: mixing_file_kind
        character(*), intent(in) :: state_name

        ! Local declarations
        integer   :: state_name_first_blank
        character(:), allocatable :: diagonal_report_path, off_diagonal_report_path
        state_name_first_blank = index(state_name," ")
        if (mixing_file_kind == 0) then
            diagonal_report_path = state_name(1:state_name_first_blank-1)//".cihyperfine"
            off_diagonal_report_path = state_name(1:state_name_first_blank-1)//".cihyperfine.off-diagonal"
        else
            diagonal_report_path = state_name(1:state_name_first_blank-1)//".hyperfine"
            off_diagonal_report_path = state_name(1:state_name_first_blank-1)//".hyperfine.off-diagonal"
        end if
        call open_required_file(hyperfine_output_unit, diagonal_report_path, &
            action="write", status="unknown", position="rewind")
        call open_required_file(summary_output_unit, off_diagonal_report_path, &
            action="write", status="unknown", position="rewind")
        return
    end subroutine open_summary_file
end module open_summary_file_interface
