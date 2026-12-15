! Checked positioning and bounded reads for all CI block storage modes.
module ci_restart_rows
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use ci_restart_units, only: restart_matrix_unit
    use rci_matrix_file_position, only: nposition
    use mpi_state, only: mpi_rank, mpi_process_count
    use mpi_io_errors, only: fail_input_io_mpi
    implicit none (type, external)
    private
    public :: begin_restart_block, read_restart_column
contains
    subroutine begin_restart_block(n)
        integer, intent(in) :: n
        integer :: record, status, order, cutoff, rank, ranks
        rewind(restart_matrix_unit, iostat=status)
        if (status /= 0) call fail_input_io_mpi(status, restart_matrix_unit, "CI restart rewind")
        do record = 1,nposition
            read(restart_matrix_unit, iostat=status)
            if (status /= 0) call fail_input_io_mpi(status, restart_matrix_unit, "CI restart positioning")
        end do
        read(restart_matrix_unit, iostat=status) order, cutoff, rank, ranks
        if (status /= 0) call fail_input_io_mpi(status, restart_matrix_unit, "CI restart header")
        if (order /= n .or. rank /= mpi_rank .or. ranks /= mpi_process_count) &
            call fail_input_io_mpi(0, restart_matrix_unit, "CI restart shard mismatch")
    end subroutine

    subroutine read_restart_column(column, count, values, partners)
        integer, intent(in) :: column
        integer, intent(out) :: count, partners(:)
        real(real64), intent(out) :: values(:)
        integer :: status
        real(real64) :: closed_shell_shift

        ! Never use a file-supplied length as an unchecked array bound.
        read(restart_matrix_unit, iostat=status) count, closed_shell_shift, &
            values(:min(column,max(0,count))), partners(:min(column,max(0,count)))
        if (status /= 0) call fail_input_io_mpi(status, restart_matrix_unit, "CI restart column")
        if (count < 1 .or. count > column) call fail_input_io_mpi(0, restart_matrix_unit, "CI restart entry count")
        if (partners(count) /= column .or. any(partners(:count-1) < 1) .or. any(partners(:count-1) >= column) .or. &
            .not. all(ieee_is_finite(values(:count)))) call fail_input_io_mpi(0, restart_matrix_unit, "Invalid CI restart row")
    end subroutine
end module ci_restart_rows
