! Summarize MPI rank information and report block-local progress.
module mpi_run_logging
    use mpi_io_errors, only: check_mpi_status
    use terminal_output, only: write_line
    use, intrinsic :: iso_fortran_env, only: output_unit
    use csf_progress, only: csf_progress_reporter
    implicit none (type, external)

    private
    public :: report_mpi_rank_values, csf_progress_reporter
contains

    ! All ranks supply a string of the same declared length. Rank 0 groups equal values in first-rank order.
    subroutine report_mpi_rank_values (rank, process_count, label, local_value, as_hosts)
        use mpi_f08, only: mpi_character, mpi_comm_world, mpi_gather

        integer, intent(in) :: rank, process_count
        character(len=*), intent(in) :: label, local_value
        logical, intent(in) :: as_hosts

        character(len=len(local_value)), allocatable :: gathered_rank_values(:)
        integer, allocatable :: rank_groups(:), group_sizes(:)
        character(32) :: rank_count
        integer :: rank_position, first_group_rank_position, group_count, mpi_return_code

        allocate (gathered_rank_values(merge(process_count, 1, rank == 0)))
        call mpi_gather (local_value, len(local_value), mpi_character, gathered_rank_values, len(local_value), &
            mpi_character, 0, mpi_comm_world, mpi_return_code)
        call check_mpi_status(mpi_return_code,"gather local_value")
        if (rank /= 0) return

        allocate (rank_groups(process_count), group_sizes(process_count))
        group_sizes = 0
        do rank_position = 1, process_count
            first_group_rank_position = findloc (gathered_rank_values(:rank_position), gathered_rank_values(rank_position), dim=1)
            rank_groups(rank_position) = first_group_rank_position
            group_sizes(first_group_rank_position) = group_sizes(first_group_rank_position) + 1
        end do
        group_count = count(group_sizes > 0)

        if (as_hosts) then
            write (output_unit, "(a,/,2(2x,a,t13,a,i0,:,/))") label, "hosts", "= ", group_count, "MPI ranks", "= ", process_count
        else if (group_count == 1) then
            call write_line(output_unit, label//" "//gathered_rank_values(1))
            return
        else
            write (output_unit, "(a)") label
        end if

        do first_group_rank_position = 1, process_count
            if (group_sizes(first_group_rank_position) == 0) cycle
            if (as_hosts) then
                write (rank_count, "(i0)") group_sizes(first_group_rank_position)
                call write_line(output_unit, "  "//trim(gathered_rank_values(first_group_rank_position))//": ranks="//rank_count)
            else
                call write_rank_ranges (trim(gathered_rank_values(first_group_rank_position)), &
                    pack([(rank_position - 1, rank_position = 1, process_count)], &
                    rank_groups == first_group_rank_position))
            end if
        end do
    end subroutine report_mpi_rank_values

    ! Write ascending, zero-based ranks as comma-separated single ranks and contiguous ranges.
    subroutine write_rank_ranges (path, ranks)
        character(*), intent(in) :: path
        integer, intent(in) :: ranks(:)

        character(:), allocatable :: line
        character(24) :: interval
        integer :: range_start_index, range_end_index

        line = "  "//path//" (ranks "

        range_start_index = 1
        do range_end_index = 1, size(ranks)
            if (range_end_index < size(ranks)) then
                if (ranks(range_end_index + 1) == ranks(range_end_index) + 1) cycle
            end if

            if (range_start_index > 1) line = line//","
            if (range_end_index > range_start_index) then
                write (interval, "(i0,a,i0)") ranks(range_start_index), "-", ranks(range_end_index)
            else
                write (interval, "(i0)") ranks(range_start_index)
            end if
            line = line//trim(interval)
            range_start_index = range_end_index + 1
        end do
        call write_line(output_unit, line//")")
    end subroutine write_rank_ranges
end module mpi_run_logging
