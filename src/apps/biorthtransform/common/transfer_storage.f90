module transfer_storage
    use iso_fortran_env, only: int64
    use memory_budget, only: checked_add
    use biorthogonal_angular_cache, only: fail_cache_output
    implicit none (type, external)
    private
    public :: start_storage, occupy, spill_records, reclaim, consume
    integer(int64), public, protected :: staging_bytes=0,scratch_live=0
contains
    subroutine start_storage()
        if (staging_bytes/=0.or.scratch_live/=0) call fail_cache_output("Unconsumed biorthogonal records")
    end subroutine

    subroutine occupy(bytes)
        integer(int64), intent(in) :: bytes
        staging_bytes = checked_add(staging_bytes,bytes)
        if (staging_bytes<0) call fail_cache_output("Biorthogonal staging size overflow")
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
    end subroutine

    subroutine consume(bytes)
        integer(int64), intent(in) :: bytes
        scratch_live = scratch_live-bytes
        if (scratch_live<0) call fail_cache_output("Biorthogonal scratch accounting")
    end subroutine
end module transfer_storage
