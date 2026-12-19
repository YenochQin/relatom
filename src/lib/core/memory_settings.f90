! Common runtime settings for host-memory policies. No MPI dependencies.
module memory_settings
    use iso_fortran_env, only: int64, error_unit
    use memory_snapshot, only: snapshot, sample_memory, parse_size, observation
    use memory_budget, only: unlimited, unknown, mib, checked_product, remaining
    use input_error_handling, only: fail_file_io
    implicit none (type, external)
    private
    public :: read_memory_policy, read_policy_mode, growth_room, observed_room
    public :: memory_report_mode, report_snapshot
    integer, parameter, public :: report_policy=0, fixed_policy=1, auto_policy=2
    type, public :: memory_policy
        integer :: mode = report_policy
        integer(int64) :: cap = unlimited
    end type
contains
    integer function memory_report_mode() result(mode)
        character(16) :: setting
        integer :: status
        call get_environment_variable('RELATOM_MEMORY_REPORT',setting,status=status)
        mode = 0
        if (status == 1) return
        if (status /= 0) call fail_file_io('RELATOM_MEMORY_REPORT',status,'Invalid report mode')
        select case(setting)
        case('off')
            return
        case('summary')
            mode = 1
        case('detail')
            mode = 2
        case default
            call fail_file_io('RELATOM_MEMORY_REPORT',0,'Expected off, summary or detail')
        end select
    end function

    subroutine report_snapshot(data,operation,rank,block)
        type(snapshot), intent(in) :: data
        character(*), intent(in) :: operation
        integer, intent(in) :: rank,block
        integer(int64) :: rate
        call system_clock(count_rate=rate)
        write(error_unit,'(*(g0))') 'memory detail rank=',rank,' block=',block,' operation=',trim(operation), &
            ' ticks=',data%ticks,' ticks_per_s=',rate,' total_B=',trim(observation(data%total)), &
            ' host_B=',trim(observation(data%available)),' cgroup_B=',trim(observation(data%cgroup)), &
            ' VmSize_B=',trim(observation(data%virtual_size)),' limit_B=',trim(observation(data%address_limit)), &
            ' RSS_B=',trim(observation(data%rss)),' peak_RSS_B=',trim(observation(data%peak_rss)), &
            ' PSS_B=',trim(observation(data%pss)),' high_remaining_B=',trim(observation(data%high)), &
            ' high_events=',trim(observation(data%high_events)),' oom_events=',trim(observation(data%oom_events))
    end subroutine

    integer function read_policy_mode(default_mode) result(mode)
        integer, intent(in) :: default_mode
        integer :: status
        character(32) :: value
        call get_environment_variable('RELATOM_MEMORY_POLICY',value,status=status)
        if (status == 1) then
            mode = default_mode
            return
        end if
        if (status /= 0 .and. status /= 1) call fail_file_io('RELATOM_MEMORY_POLICY',status,'Invalid policy')
        select case(value)
        case('auto')
            mode = auto_policy
        case('fixed')
            mode = fixed_policy
        case('report')
            mode = report_policy
        case default
            call fail_file_io('RELATOM_MEMORY_POLICY',0,'Expected report, fixed or auto')
        end select
    end function

    function read_memory_policy(variable,allow_zero) result(policy)
        logical, intent(in) :: allow_zero
        character(*), intent(in) :: variable
        type(memory_policy) :: policy
        integer :: status
        character(32) :: value
        ! Sorting and contraction caches share a default. Solver enforcement is opt-in.
        policy%mode = read_policy_mode(auto_policy)
        call get_environment_variable(variable,value,status=status)
        if (status == 1) return
        policy%cap = checked_product(parse_size(value),mib)
        if (status /= 0 .or. policy%cap < 0 .or. (policy%cap == 0 .and. .not. allow_zero) .or. &
            verify(trim(value),'0123456789') /= 0) &
            call fail_file_io(variable,status, &
                merge('Expected nonnegative integer MiB','Expected positive integer MiB   ',allow_zero))
    end function

    ! A fresh local sample can only reduce a grant, never enlarge it.
    integer(int64) function growth_room(pressure) result(bytes)
        logical, optional, intent(in) :: pressure
        bytes = observed_room(pressure)
    end function

    integer(int64) function observed_room(pressure,source,prefix,operation,block) result(bytes)
        logical, optional, intent(in) :: pressure
        character(*), optional, intent(out) :: source
        character(*), optional, intent(in) :: prefix
        character(*), optional, intent(in) :: operation
        integer, optional, intent(in) :: block
        type(snapshot) :: data
        integer(int64) :: address
        logical :: detail
        detail = .false.
        if (present(operation) .and. present(block)) detail = memory_report_mode() == 2
        call sample_memory(data,prefix=prefix,detail=detail)
        if (detail) call report_snapshot(data,operation,0,block)
        address = remaining(data%address_limit,data%virtual_size)
        bytes = data%available
        if (data%cgroup >= 0) bytes = min(bytes,data%cgroup)
        if (address >= 0) bytes = min(bytes,address)
        if (any([data%available,data%cgroup,address] == 0)) bytes = 0
        if (present(pressure)) then
            if (pressure .and. data%high >= 0) bytes = min(bytes,data%high)
        end if
        if (bytes > 0) then
            if ((data%cgroup < 0 .and. data%cgroup /= unlimited) .or. &
                (address < 0 .and. address /= unlimited)) bytes = unknown
        end if
        if (present(source)) then
            source = 'host'
            if (bytes == data%cgroup) source = 'cgroup'
            if (bytes == address) source = 'address_space'
            if (bytes < 0) source = 'unknown_headroom'
        end if
        if (bytes > 0) bytes = bytes/2
    end function

end module memory_settings
