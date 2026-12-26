! Open the mixing output file and write its program-specific header.
module open_mixing_output_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: open_mixing_output
contains

    subroutine open_mixing_output(mixing_output_path)
        ! Module dependencies
        use calculation_file_units, only: mixing_output_unit
        use mixing_file_format, only: open_mixing_stream
        use mpi_io_errors, only: fail_input_io_mpi
        implicit none (type, external)

        ! Arguments
        character, intent(in) :: mixing_output_path*(*)

        ! Local declarations
        integer :: open_status
        call open_mixing_stream(mixing_output_path, mixing_output_unit, open_status)
        if (open_status /= 0) call fail_input_io_mpi(open_status, mixing_output_unit, &
            "Cannot create RMCDHF mixing stream: "//trim(mixing_output_path))
        return
    end subroutine open_mixing_output
end module open_mixing_output_interface
