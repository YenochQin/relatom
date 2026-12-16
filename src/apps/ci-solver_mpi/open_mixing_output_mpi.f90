! Select ASF roots and open the indexed CI mixing stream.
module open_mixing_output_mpi_interface
    implicit none (type, external)
    private
    public :: open_mixing_output_mpi
contains
    subroutine open_mixing_output_mpi(state_path_prefix, block_labels, options)
        use solver_dimensions, only: davidson_options
        use calculation_state_files, only: ci_mixing_suffix
        use calculation_file_units, only: mixing_output_unit
        use read_ci_mixing_coefficients_mpi_interface, only: read_ci_mixing_coefficients_mpi
        use mixing_file_format, only: open_mixing_stream
        use mpi_state, only: mpi_rank
        use mpi_io_errors, only: fail_input_io_mpi
        type(davidson_options), intent(in) :: options
        character(*), intent(in) :: state_path_prefix
        character(8), intent(in) :: block_labels(*)
        integer :: output_io_status

        call read_ci_mixing_coefficients_mpi(block_labels, options)
        if (mpi_rank /= 0) return
        call open_mixing_stream(trim(state_path_prefix)//ci_mixing_suffix, mixing_output_unit, output_io_status)
        if (output_io_status /= 0) call fail_input_io_mpi(output_io_status, mixing_output_unit, "Cannot create CI mixing stream")
    end subroutine
end module open_mixing_output_mpi_interface
