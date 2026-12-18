! Common runtime settings for host-memory policies. No MPI dependencies.
module memory_settings
    use iso_fortran_env, only: int64
    use memory_snapshot, only: snapshot, sample_memory, parse_size
    use memory_budget, only: unlimited, unknown, mib, checked_product, remaining
    use input_error_handling, only: fail_file_io
    implicit none (type, external)
    private
    public :: read_memory_policy, growth_room
    integer, parameter, public :: report_policy=0, fixed_policy=1, auto_policy=2
    type, public :: memory_policy
        integer :: mode = report_policy
        integer(int64) :: cap = unlimited
    end type
contains
    function read_memory_policy(parallel,variable,allow_zero) result(policy)
        logical, intent(in) :: parallel,allow_zero
        character(*), intent(in) :: variable
        type(memory_policy) :: policy
        integer :: status
        character(32) :: value
        call get_environment_variable('RELATOM_MEMORY_POLICY',value,status=status)
        if (status == 1) value = merge('report','auto  ',parallel)
        if (status /= 0 .and. status /= 1) call fail_file_io('RELATOM_MEMORY_POLICY',status,'Invalid policy')
        select case(value)
        case('auto')
            policy%mode = auto_policy
        case('fixed')
            policy%mode = fixed_policy
        case('report')
            policy%mode = report_policy
        case default
            call fail_file_io('RELATOM_MEMORY_POLICY',0,'Expected report, fixed or auto')
        end select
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
        type(snapshot) :: data
        integer(int64) :: address
        call sample_memory(data)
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
        if (bytes > 0) bytes = bytes/2
    end function

end module memory_settings
