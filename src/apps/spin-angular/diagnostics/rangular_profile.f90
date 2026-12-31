! Collect and report optional timing details for spin-angular coefficient generation.
module rangular_profile
    ! Module dependencies
    use iso_fortran_env, only: int64, real64
    implicit none (type, external)

    ! Module interface
    private
    public :: record_stage_seconds, stage_seconds
    public :: open_stage_profile, close_stage_profile, stage_clock, record_stage, detailed_stage_timing

    type, public :: stage_total
        real(real64) :: seconds = 0.0_real64
        integer(int64) :: calls = 0_int64
    contains
        procedure :: add => add_interval
    end type

    type, public :: pair_loop_profile
        type(stage_total) :: one_electron, two_electron, staging, reuse_cache
    contains
        procedure :: report => report_pair_loop
    end type

    ! Module state
    integer, save :: profile_unit = 0
    logical, public, protected, save :: profile_enabled = .false.
    integer(int64), save :: ticks_per_second=0
    logical, save :: detailed_stage_timing = .false.
contains
    subroutine open_stage_profile(filename, detailed)
        ! Arguments
        character(len=*), intent(in) :: filename
        logical, intent(in), optional :: detailed

        ! Local declarations
        integer :: open_status
        logical :: exists
        detailed_stage_timing = .false.
        if (present(detailed)) detailed_stage_timing = detailed
        if (len_trim(filename) == 0) then
            if (detailed_stage_timing) error stop "--timing-detail requires --timings"
            return
        end if
        ! Guard existing reports before STATUS="NEW"; a failed AOCC
        ! output connection can otherwise unlink the existing path.
        inquire(file=filename,exist=exists,iostat=open_status)
        if (open_status /= 0) error stop "Cannot inspect report path"
        if (exists) error stop "Cannot create timings file (it must not already exist)"
        open(newunit=profile_unit, file=filename, status="new", action="write", iostat=open_status)
        if (open_status /= 0) error stop "Cannot create timings file (it must not already exist)"
        call system_clock(count_rate=ticks_per_second)
        if (ticks_per_second<=0) error stop "Monotonic wall clock unavailable"
        profile_enabled = .true.
        write(profile_unit, "(A)") "stage,block,channel,wall_seconds,records,storage"
    end subroutine open_stage_profile

    function stage_clock() result(clock_count)
        ! Arguments
        integer(int64) :: clock_count
        clock_count = 0_int64
        if (profile_enabled) call system_clock(count=clock_count)
    end function stage_clock

    real(real64) function stage_seconds(ticks) result(seconds)
        integer(int64), intent(in) :: ticks
        seconds=0
        if (profile_enabled) seconds=real(ticks,real64)/real(ticks_per_second,real64)
    end function

    function stage_elapsed_seconds(start_count) result(elapsed_seconds)
        ! Arguments
        integer(int64), intent(in) :: start_count
        real(real64) :: elapsed_seconds

        ! Local declarations
        integer(int64) :: finish_count, clock_rate, maximum_count, elapsed_count
        elapsed_seconds = 0.0_real64
        if (.not. profile_enabled) return
        call system_clock(count=finish_count, count_rate=clock_rate, count_max=maximum_count)
        if (clock_rate <= 0) error stop "Monotonic wall clock unavailable"
        elapsed_count = finish_count - start_count
        if (finish_count < start_count) elapsed_count = (maximum_count-start_count) + finish_count + 1_int64
        elapsed_seconds = real(elapsed_count,real64)/real(clock_rate,real64)
    end function stage_elapsed_seconds

    subroutine record_stage(stage_name, block_index, start_count, record_count, channel, storage)
        ! Arguments
        character(len=*), intent(in) :: stage_name
        integer, intent(in) :: block_index
        integer(int64), intent(in) :: start_count
        integer(int64), intent(in), optional :: record_count
        integer, intent(in), optional :: channel
        character(len=*), intent(in), optional :: storage

        if (.not. profile_enabled) return
        call record_stage_seconds(stage_name, block_index, stage_elapsed_seconds(start_count), record_count, channel, storage)
    end subroutine record_stage

    subroutine add_interval(total, started)
        class(stage_total), intent(inout) :: total
        integer(int64), intent(in) :: started

        total%seconds = total%seconds + stage_elapsed_seconds(started)
        total%calls = total%calls + 1_int64
    end subroutine add_interval

    subroutine report_pair_loop(timing, block_index, include_cache)
        class(pair_loop_profile), intent(in) :: timing
        integer, intent(in) :: block_index
        logical, intent(in) :: include_cache

        if (.not. detailed_stage_timing) return
        call record_stage_seconds("pair_loop_one_electron_kernel", block_index, &
            timing%one_electron%seconds, timing%one_electron%calls, storage="detail")
        call record_stage_seconds("pair_loop_two_electron_kernel", block_index, &
            timing%two_electron%seconds, timing%two_electron%calls, storage="detail")
        call record_stage_seconds("pair_loop_staging", block_index, &
            timing%staging%seconds, timing%staging%calls, storage="detail")
        if (include_cache) call record_stage_seconds("pair_loop_reuse_cache", block_index, &
            timing%reuse_cache%seconds, timing%reuse_cache%calls, storage="detail")
    end subroutine report_pair_loop

    subroutine record_stage_seconds(stage_name, block_index, elapsed_seconds, record_count, channel, storage)
        ! Arguments
        character(len=*), intent(in) :: stage_name
        integer, intent(in) :: block_index
        real(real64), intent(in) :: elapsed_seconds
        integer(int64), intent(in), optional :: record_count
        integer, intent(in), optional :: channel
        character(len=*), intent(in), optional :: storage

        ! Local declarations
        integer(int64) :: reported_records
        integer :: reported_channel
        character(len=24) :: reported_storage
        if (.not. profile_enabled) return
        reported_records = -1_int64
        if (present(record_count)) reported_records = record_count
        reported_channel = -1
        if (present(channel)) reported_channel = channel
        reported_storage = "unspecified"
        if (present(storage)) reported_storage = storage
        call write_stage_row(stage_name, block_index, reported_channel, max(0.0_real64, elapsed_seconds), &
            reported_records, reported_storage)
    end subroutine record_stage_seconds

    subroutine write_stage_row(stage_name, block_index, channel, elapsed_seconds, record_count, storage)
        ! Arguments
        character(len=*), intent(in) :: stage_name, storage
        integer, intent(in) :: block_index, channel
        integer(int64), intent(in) :: record_count
        real(real64), intent(in) :: elapsed_seconds
        write(profile_unit, '(A,",",I0,",",I0,",",ES24.16E3,",",I0,",",A)') &
            stage_name, block_index, channel, elapsed_seconds, record_count, trim(storage)
        flush(profile_unit)
    end subroutine write_stage_row

    subroutine close_stage_profile()
        integer :: status
        if (profile_enabled) then
            close(profile_unit,iostat=status)
            if (status /= 0) error stop "Cannot close angular timings file"
        end if
        profile_enabled = .false.
        detailed_stage_timing = .false.
    end subroutine close_stage_profile

end module rangular_profile
