module transfer_storage
    use iso_fortran_env, only: int64
    use memory_budget, only: checked_add
    use biorthogonal_angular_cache, only: fail_cache_output
    implicit none (type, external)
    private
    public :: start_storage, occupy, spill_records, reclaim, consume
    integer(int64), public, protected :: staging_bytes=0,scratch_live=0
    integer(int64), public, protected :: scratch_peak=0,scratch_written=0,staging_peak=0
contains
    subroutine start_storage()
        if (staging_bytes/=0.or.scratch_live/=0) call fail_cache_output("Unconsumed biorthogonal records")
        scratch_peak = 0
        scratch_written = 0
        staging_peak = 0
    end subroutine

    subroutine occupy(bytes)
        integer(int64), intent(in) :: bytes
        staging_bytes = checked_add(staging_bytes,bytes)
        if (staging_bytes<0) call fail_cache_output("Biorthogonal staging size overflow")
        staging_peak = max(staging_peak,staging_bytes)
    end subroutine

    subroutine reclaim(bytes)
        integer(int64), intent(in) :: bytes
        staging_bytes = staging_bytes-bytes
        if (staging_bytes<0) call fail_cache_output("Biorthogonal staging accounting")
    end subroutine

    subroutine spill_records(bytes)
        integer(int64), intent(in) :: bytes
        scratch_live = checked_add(scratch_live,bytes)
        if (scratch_live<0) call fail_cache_output("Biorthogonal scratch size overflow")
        scratch_written = checked_add(scratch_written,bytes)
        if (scratch_written<0) call fail_cache_output("Biorthogonal total scratch size overflow")
        scratch_peak = max(scratch_peak,scratch_live)
    end subroutine

    subroutine consume(bytes)
        integer(int64), intent(in) :: bytes
        scratch_live = scratch_live-bytes
        if (scratch_live<0) call fail_cache_output("Biorthogonal scratch accounting")
    end subroutine
end module transfer_storage
