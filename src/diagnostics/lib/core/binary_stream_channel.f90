module binary_stream_channel
    use iso_fortran_env, only: int8, int64
    use binary_stream_io, only: stream_state, write_octets, flush_unit
    implicit none (type, external)
    private
    public :: write_chunk, flush_channel
    ! Optional timing at the actual Fortran stream calls. It does not imply device completion.
    type, public :: stream_write_metrics
        logical :: enabled=.false.
        integer(int64) :: calls=0,bytes=0,ticks=0,longest=0,flushes=0,flush_ticks=0
    end type

    type, extends(stream_state), public :: stream_channel
        type(stream_write_metrics) :: metrics
    end type
contains
    subroutine finish_write(metrics,started,n)
        type(stream_write_metrics), intent(inout) :: metrics
        integer(int64), intent(in) :: started
        integer, intent(in) :: n
        integer(int64) :: now
        call system_clock(now)
        metrics%calls=metrics%calls+1
        metrics%bytes=metrics%bytes+n
        metrics%ticks=metrics%ticks+(now-started)
        metrics%longest=max(metrics%longest,now-started)
    end subroutine

    subroutine write_chunk(state,unit,position,bytes,path,operation)
        type(stream_channel), intent(inout) :: state
        integer, intent(in) :: unit
        integer(int64), intent(in) :: position
        integer(int8), intent(in) :: bytes(:)
        character(*), intent(in) :: path,operation
        integer(int64) :: started
        logical :: timed
        timed = state%metrics%enabled
        if (timed) call system_clock(started)
        call write_octets(state%stream_state,unit,position,bytes,path,operation)
        if (timed) call finish_write(state%metrics,started,size(bytes))
    end subroutine

    subroutine flush_channel(state,unit,path)
        type(stream_channel), intent(inout) :: state
        integer, intent(in) :: unit
        character(*), intent(in) :: path
        integer(int64) :: started,now
        logical :: timed
        timed = state%metrics%enabled
        if (timed) call system_clock(started)
        call flush_unit(state%stream_state,unit,path)
        if (timed) then
            call system_clock(now)
            state%metrics%flushes=state%metrics%flushes+1
            state%metrics%flush_ticks=state%metrics%flush_ticks+(now-started)
        end if
    end subroutine
end module binary_stream_channel
