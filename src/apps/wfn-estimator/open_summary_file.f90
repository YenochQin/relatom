module open_summary_file_interface
    use input_error_handling, only: open_required_file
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

        call open_required_file(summary_output_unit,default_summary_path,action="write",status="unknown",position="rewind")
    end subroutine open_summary_file
end module open_summary_file_interface
