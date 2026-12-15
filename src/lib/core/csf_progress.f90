! Report the current CSF with a wall-clock interval based on the block size.
module csf_progress
    use terminal_output, only: write_line
    use, intrinsic :: iso_fortran_env, only: int64, output_unit
    implicit none (type, external)
    private
    public :: csf_progress_reporter, report_csf_completion

    type :: csf_progress_reporter
        private
        integer(int64) :: last_report_tick = -1_int64
        integer(int64) :: interval_ticks = 0_int64
    contains
        procedure :: report => report_csf_progress
    end type csf_progress_reporter
contains

    ! Each reporting rank uses a fresh reporter for each basis, block or block pair.
    subroutine report_csf_progress(progress, phase, block_index, csf_index, csf_count, distributed, final_block_index, &
        reporting_rank)
        class(csf_progress_reporter), intent(inout) :: progress
        character(*), intent(in) :: phase
        integer, intent(in) :: csf_index, csf_count
        integer, intent(in), optional :: block_index
        logical, intent(in), optional :: distributed
        integer, intent(in), optional :: final_block_index, reporting_rank
        integer(int64) :: current_tick, ticks_per_second, interval_seconds
        character(32) :: block_label
        character(24) :: rank_suffix
        character(len(phase) + 96) :: progress_line

        call system_clock(current_tick)
        if (progress%last_report_tick >= 0) then
            if (current_tick < 0) return
            if (current_tick >= progress%last_report_tick) then
                if (current_tick - progress%last_report_tick < progress%interval_ticks) return
            end if
        end if

        select case (csf_count)
        case (:999)
            interval_seconds = 1
        case (1000:9999)
            interval_seconds = 5
        case (10000:99999)
            interval_seconds = 10
        case default
            interval_seconds = 20
        end select

        block_label = ""
        if (present(block_index)) then
            if (present(final_block_index)) then
                write (block_label, "(a,i0,a,i0)") " blocks ", block_index, " -> ", final_block_index
            else
                write (block_label, "(a,i0)") " block ", block_index
            end if
        end if
        rank_suffix = ""
        if (present(reporting_rank)) then
            write (rank_suffix, "(a,i0,a)") " (rank ", reporting_rank, ")"
        else if (present(distributed)) then
            if (distributed) rank_suffix = " (rank 0)"
        end if
        write (progress_line, "(3a,i0,a,i0,a)") trim(phase), trim(block_label), &
            ": CSF ", csf_index, "/", csf_count, trim(rank_suffix)
        call write_line(output_unit, progress_line)
        flush (output_unit)
        call system_clock(current_tick, ticks_per_second)
        progress%last_report_tick = max(current_tick, 0_int64)
        progress%interval_ticks = interval_seconds * ticks_per_second
    end subroutine report_csf_progress

    ! Call after the CSF loops and any existing reductions have completed.
    subroutine report_csf_completion(phase, csf_count)
        character(*), intent(in) :: phase
        integer, intent(in) :: csf_count
        character(len(phase) + 32) :: progress_line

        write (progress_line, "(2a,i0,a)") trim(phase), " complete (", csf_count, " CSFs)"
        call write_line(output_unit, progress_line)
        flush (output_unit)
    end subroutine report_csf_completion
end module csf_progress
