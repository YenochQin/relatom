! Checked positioning and bounded reads for all CI block storage modes.
module ci_restart_rows
    use, intrinsic :: iso_fortran_env, only: real64
    use rci_restart_records, only: read_matrix_header, read_matrix_row
    use ci_restart_units, only: restart_matrix_unit
    use mpi_state, only: mpi_rank, mpi_process_count
    use mpi_io_errors, only: abort_input_mpi
    implicit none (type, external)
    private
    public :: begin_restart_block, read_restart_column
contains
    subroutine begin_restart_block(n)
        integer, intent(in) :: n
        call read_matrix_header(restart_matrix_unit, n, mpi_rank, mpi_process_count, abort_input_mpi)
    end subroutine

    subroutine read_restart_column(column, count, values, partners)
        integer, intent(in) :: column
        integer, intent(out) :: count, partners(:)
        real(real64), intent(out) :: values(:)
        call read_matrix_row(restart_matrix_unit, column, count, values, partners, abort_input_mpi)
    end subroutine
end module ci_restart_rows
