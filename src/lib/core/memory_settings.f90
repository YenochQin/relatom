module memory_settings
    use iso_fortran_env, only: int64
    use memory_snapshot, only: snapshot, sample_memory
    use input_error_handling, only: fail_file_io
    use memory_policy_rules, only: read_policy_mode, read_memory_policy, slurm_cache_share, &
        memory_policy, report_policy, fixed_policy, auto_policy, slurm_baseline, local_capacity, capacity_limit
    implicit none (type, external)
    private
    public :: read_memory_policy, read_policy_mode, observed_room, growth_room
    public :: slurm_cache_share, validate_memory_options
    public :: memory_policy, report_policy, fixed_policy, auto_policy, slurm_baseline
contains
    subroutine validate_memory_options()
        character(16) :: setting
        integer :: status
        character(4096) :: program
        call get_environment_variable('RELATOM_MEMORY_REPORT',setting,status=status)
        if (status == 1) return
        if (status /= 0) call fail_file_io('RELATOM_MEMORY_REPORT',status,'Invalid report mode')
        select case(setting)
        case('off')
            return
        case('summary','detail')
            call get_command_argument(0,program)
            call fail_file_io('RELATOM_MEMORY_REPORT',0,'Use '//trim(program(scan(program,'/',back=.true.)+1:))//'_diag')
        case default
            call fail_file_io('RELATOM_MEMORY_REPORT',0,'Expected off, summary or detail')
        end select
    end subroutine

    integer(int64) function observed_room(cache_workspace) result(bytes)
        integer(int64), optional, intent(in) :: cache_workspace
        type(snapshot) :: data
        type(capacity_limit) :: limit
        call sample_memory(data)
        limit = local_capacity(data,1,.false.,cache_workspace)
        bytes = limit%bytes
    end function

    ! A rank-local recheck can only tighten a previously granted allowance.
    integer(int64) function growth_room(pressure,shared_ranks) result(bytes)
        logical, optional, intent(in) :: pressure
        integer, optional, intent(in) :: shared_ranks
        integer :: members
        logical :: recheck
        type(snapshot) :: data
        type(capacity_limit) :: limit
        members = 1
        if (present(shared_ranks)) members = shared_ranks
        recheck = .false.
        if (present(pressure)) recheck = pressure
        call sample_memory(data)
        limit = local_capacity(data,members,recheck)
        bytes = limit%bytes
    end function
end module memory_settings
