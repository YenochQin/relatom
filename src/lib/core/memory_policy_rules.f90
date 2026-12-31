! Resource policy and arithmetic shared by all callers.
module memory_policy_rules
    use iso_fortran_env, only: int64
    use memory_budget, only: unlimited, unknown, mib, checked_product, checked_add, remaining
    use memory_resources, only: resource_limits, parse_size
    use input_error_handling, only: fail_file_io
    implicit none (type, external)
    private
    public :: read_policy_mode, read_memory_policy, slurm_cache_share, local_capacity
    integer, parameter, public :: report_policy=0, fixed_policy=1, auto_policy=2
    ! The existing per-cache MiB limits can reduce this ceiling, never raise it.
    integer(int64), parameter, public :: slurm_baseline = 64*mib
    type, public :: memory_policy
        integer :: mode = report_policy
        integer(int64) :: cap = unlimited
    end type

    integer, parameter, public :: host_limit=1, group_limit=2, high_limit=3, address_limit=4, job_limit=5, missing_limit=6
    type, public :: capacity_limit
        integer(int64) :: bytes = unknown
        integer :: binding = host_limit
    end type
contains
    integer function read_policy_mode(default_mode) result(mode)
        integer, intent(in) :: default_mode
        integer :: status
        character(32) :: value
        mode = default_mode
        call get_environment_variable('RELATOM_MEMORY_POLICY',value,status=status)
        if (status == 1) return
        if (status /= 0) call fail_file_io('RELATOM_MEMORY_POLICY',status,'Invalid policy')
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

    ! The quota is a ceiling only. Without a same-scope usage observation
    ! it cannot prove free bytes or cause a mandatory shortfall by itself.
    pure integer(int64) function slurm_cache_share(quota,committed,needed,members) result(share)
        integer(int64), intent(in) :: quota,committed,needed
        integer, intent(in) :: members
        share = slurm_baseline
        if (quota > 0) share = min(share,remaining(remaining(quota/2,committed),needed)/members)
    end function

    pure function local_capacity(data,members,recheck,cache_workspace) result(limit)
        type(resource_limits), intent(in) :: data
        integer, intent(in) :: members
        logical, intent(in) :: recheck
        integer(int64), optional, intent(in) :: cache_workspace
        type(capacity_limit) :: limit
        integer(int64) :: address,bytes
        logical :: unverified
        unverified = data%scheduled .and. (data%cgroup == unlimited .or. data%legacy_groups)
        address = remaining(data%address_limit,data%virtual_size)
        bytes = data%available
        if (data%cgroup >= 0 .and. data%cgroup <= bytes) then
            bytes = data%cgroup
            limit%binding = group_limit
        end if
        if (recheck .and. data%high >= 0 .and. data%high <= bytes) then
            bytes = data%high
            limit%binding = high_limit
        end if
        ! This is a brake, not a second allocation round. Use the whole local
        ! domain even when the tightest ancestor covers only a subset.
        if (members <= 0) then
            bytes = unknown
        else if (bytes >= 0) then
            bytes = bytes/members
            if (address >= 0 .and. address <= bytes) then
                bytes = address
                limit%binding = address_limit
            end if
            bytes = bytes/2
        end if
        if (any([data%available,data%cgroup,address] == 0)) bytes = 0
        if (recheck .and. data%high == 0) bytes = 0
        if (bytes > 0) then
            if (address < 0 .and. address /= unlimited) bytes = unknown
            if (data%cgroup < 0 .and. data%cgroup /= unlimited .and. .not. unverified) bytes = unknown
            if (unverified .and. .not. recheck) then
                ! Only opted-in serial caches may use the bounded fallback.
                if (present(cache_workspace)) then
                    bytes = min(bytes,checked_add(cache_workspace, &
                        slurm_cache_share(data%quota,0_int64,cache_workspace,members)))
                    limit%binding = job_limit
                else if (data%legacy_groups) then
                    bytes = unknown
                end if
            end if
        end if
        if (bytes < 0) limit%binding = missing_limit
        limit%bytes = bytes
    end function
end module memory_policy_rules
