! Optional stage timing for the serial MCDHF solver (Plan 0023-1 A2).
module solver_profile
    use iso_fortran_env, only: int64, real64
    implicit none (type, external)

    ! Module interface
    private
    public :: open_solver_profile, close_solver_profile, solver_profile_enabled, solver_now, record_solver_stage

    ! Module state
    logical, save :: profile_enabled = .false.
    integer, save :: profile_unit = -1
contains
    subroutine open_solver_profile(filename)
        ! Arguments
        character(len=*), intent(in) :: filename

        ! Local declarations
        integer :: open_status
        if (len_trim(filename) == 0) return
        open(newunit=profile_unit, file=filename, status="new", action="write", iostat=open_status)
        if (open_status /= 0) error stop "Cannot create solver timings file (it must not already exist)"
        profile_enabled = .true.
        write(profile_unit, "(A)") "stage,block,orbital,channel,wall_seconds,records,bytes,source"
    end subroutine open_solver_profile

    logical function solver_profile_enabled()
        solver_profile_enabled = profile_enabled
    end function solver_profile_enabled

    real(real64) function solver_now()
        integer(int64) :: clock_count, clock_rate
        solver_now = 0.0_real64
        if (.not. profile_enabled) return
        call system_clock(count=clock_count, count_rate=clock_rate)
        if (clock_rate <= 0) error stop "Monotonic wall clock unavailable"
        solver_now = real(clock_count, real64)/real(clock_rate, real64)
    end function solver_now

    subroutine record_solver_stage(stage_name, block_index, orbital_index, channel, elapsed_seconds, records, bytes, source)
        ! Arguments
        character(len=*), intent(in) :: stage_name
        integer, intent(in) :: block_index, orbital_index, channel
        real(real64), intent(in) :: elapsed_seconds
        integer(int64), intent(in), optional :: records, bytes
        character(len=*), intent(in), optional :: source

        ! Local declarations
        integer(int64) :: reported_records, reported_bytes
        character(len=24) :: reported_source
        if (.not. profile_enabled) return
        reported_records = -1_int64
        if (present(records)) reported_records = records
        reported_bytes = -1_int64
        if (present(bytes)) reported_bytes = bytes
        reported_source = "unspecified"
        if (present(source)) reported_source = source
        write(profile_unit, '(A,",",I0,",",I0,",",I0,",",ES24.16E3,",",I0,",",I0,",",A)') kstage(stage_name), &
            block_index, orbital_index, channel, max(0.0_real64, elapsed_seconds), reported_records, reported_bytes, &
            trim(reported_source)
        flush(profile_unit)
    end subroutine record_solver_stage

    pure function kstage(stage_name) result(value)
        character(len=*), intent(in) :: stage_name
        character(len=len(stage_name)) :: value
        value = stage_name
    end function kstage

    subroutine close_solver_profile()
        if (profile_enabled) close(profile_unit)
        profile_enabled = .false.
        profile_unit = -1
    end subroutine close_solver_profile
end module solver_profile
