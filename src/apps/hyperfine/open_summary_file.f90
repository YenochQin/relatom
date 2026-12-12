module open_summary_file_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: open_summary_file
contains

    ! Open the formatted hyperfine result files.
    subroutine open_summary_file(state_name, mixing_file_kind)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: error_unit
        use calculation_file_units, only: hyperfine_output_unit, summary_output_unit
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: mixing_file_kind
        character(*), intent(in) :: state_name

        ! Local declarations
        integer   :: state_name_first_blank, open_status
        character(:), allocatable :: diagonal_report_path, off_diagonal_report_path
        state_name_first_blank = index(state_name," ")
        if (mixing_file_kind == 0) then
            diagonal_report_path = state_name(1:state_name_first_blank-1)//".cihyperfine"
            off_diagonal_report_path = state_name(1:state_name_first_blank-1)//".cihyperfine.off-diagonal"
        else
            diagonal_report_path = state_name(1:state_name_first_blank-1)//".hyperfine"
            off_diagonal_report_path = state_name(1:state_name_first_blank-1)//".hyperfine.off-diagonal"
        end if
        open (newunit=hyperfine_output_unit, file=diagonal_report_path, form="formatted", status="unknown", &
            position="rewind", iostat=open_status)
        if (open_status /= 0) then
            write (error_unit, *) "Error when opening", diagonal_report_path
            stop
        end if
        open (newunit=summary_output_unit, file=off_diagonal_report_path, form="formatted", status="unknown", &
            position="rewind", iostat=open_status)
        if (open_status /= 0) then
            write (error_unit, *) "Error when opening", off_diagonal_report_path
            stop
        end if
        return
    end subroutine open_summary_file
end module open_summary_file_interface
