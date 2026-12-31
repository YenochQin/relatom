module angular_cache_statistics
    use iso_fortran_env, only: int64
    implicit none (type, external)
    private
    integer(int64), public :: probes, bypasses
    integer :: report_unit = 0
    logical :: report_open = .false.
    public :: open_cache_report, report_cache, close_cache_report
contains
    subroutine open_cache_report(statistics_path,reuse_requested)
        character(*), intent(in) :: statistics_path
        logical, intent(in) :: reuse_requested
        integer :: open_status
        logical :: exists
        if (len_trim(statistics_path) == 0) return
        if (.not. reuse_requested) error stop "--reuse-stats requires --reuse-cache-mib > 0"
        ! Guard existing reports before STATUS="NEW"; a failed AOCC
        ! output connection can otherwise unlink the existing path.
        inquire(file=statistics_path,exist=exists,iostat=open_status)
        if (open_status /= 0) error stop "Cannot inspect report path"
        if (exists) error stop "Cannot create reuse statistics file (it must not already exist)"
        open(newunit=report_unit, file=statistics_path, status="new", action="write", iostat=open_status)
        if (open_status /= 0) error stop "Cannot create reuse statistics file (it must not already exist)"
        report_open = .true.
        write(report_unit,"(A)") "block,pairs,hits,misses,bypasses,not_stored,entries,probes," // &
            "cache_reserved_bytes,cache_used_bytes,cache_limit_bytes"
    end subroutine

    subroutine report_cache(block,pairs,hits,entries,reserved,used,limit)
        integer, intent(in) :: block,entries
        integer(int64), intent(in) :: pairs,hits,reserved,used,limit
        integer(int64) :: misses
        if (.not. report_open) return
        ! Entries are never evicted. Each stored miss creates exactly one entry.
        misses = pairs-hits-bypasses
        write(report_unit,'(I0,10(",",I0))') block,pairs,hits,misses,bypasses,misses-entries,entries,probes,reserved,used,limit
        flush(report_unit)
    end subroutine

    subroutine close_cache_report()
        integer :: status
        if (report_open) then
            close(report_unit,iostat=status)
            if (status /= 0) error stop "Cannot close angular reuse statistics"
        end if
        report_open = .false.
    end subroutine
end module angular_cache_statistics
