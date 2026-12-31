! Private cache demand for a complete density epoch. One block's scratch is live.
module contraction_budget
    use iso_fortran_env, only: int64, real64, error_unit
    use memory_settings, only: memory_policy, read_memory_policy, report_policy, auto_policy, observed_room
    use memory_budget, only: remaining, mib, unlimited
    use angular_solver_input, only: angular_input
    use contraction_requirements, only: cache_requirements, cache_requirements_for
    use potential_group_index, only: configure_potential_index
    use input_error_handling, only: fail_file_io
    implicit none (type, external)
    private
    public :: allocate_group_storage,cache_requirements
    public :: configure_density, measure_cache, apply_cache_grant, plan_serial_cache
    type(memory_policy), public, protected :: policy
    integer(int64), public, protected :: cache_budget=0
    character(8), public, protected :: density_policy='block'
    logical, public, protected :: parallel_cache=.false.
contains
    subroutine configure_density(parallel)
        use application_config, only: cfg_text
        logical, optional, intent(in) :: parallel

        parallel_cache = .false.
        if (present(parallel)) parallel_cache = parallel
        call configure_potential_index()
        policy = read_memory_policy('RELATOM_CONTRACTION_MIB',.true.)
        density_policy = cfg_text("density_mode","block")
        cache_budget = policy%cap
        if (cache_budget == unlimited) cache_budget = merge(0_int64,64*mib,policy%mode == auto_policy)
    end subroutine

    subroutine measure_cache(needs,required)
        type(cache_requirements), intent(out) :: needs
        logical, optional, intent(in) :: required(:)
        call cache_requirements_for(policy,density_policy,needs,required)
    end subroutine

    ! Allocate only the full table. A partial allocation cannot become a cache hit.
    subroutine allocate_group_storage(needs,labels,values,bounds,success)
        type(cache_requirements), intent(in) :: needs
        integer, allocatable, intent(out) :: labels(:)
        real(real64), allocatable, intent(out) :: values(:)
        integer(int64), allocatable, intent(out) :: bounds(:,:,:)
        logical, intent(out) :: success
        integer :: last_channel,blocks,status
        success = .false.
        if (needs%table > cache_budget) return
        last_channel = 32+angular_input%file%header%max_multipole_rank
        blocks = size(angular_input%file%blocks)
        allocate(labels(needs%groups),values(needs%groups),bounds(2,31:last_channel,blocks),stat=status)
        success = status == 0
        if (success) then
            return
        end if
        if (allocated(labels)) deallocate(labels)
        if (allocated(values)) deallocate(values)
        if (allocated(bounds)) deallocate(bounds)
    end subroutine

    subroutine apply_cache_grant(needs,grant)
        type(cache_requirements), intent(in) :: needs
        integer(int64), intent(in) :: grant
        if (policy%mode /= report_policy) then
            ! Replay needs no elastic storage and is safe for unknown allowances.
            cache_budget = max(0_int64,min(needs%demand,grant))
        end if
    end subroutine

    subroutine plan_serial_cache(needs)
        type(cache_requirements), intent(in) :: needs
        integer(int64) :: room
        if (allocated(angular_input%resident)) then
            ! Serial input is already in memory. Honor explicit table limits without
            ! depending on Linux node telemetry or re-reading the angular file.
            call apply_cache_grant(needs,needs%demand)
            return
        end if
        if (policy%mode == report_policy) return
        if (policy%mode == auto_policy) then
            room = observed_room(cache_workspace=needs%workspace)
        else
            room = observed_room()
        end if
        if (room >= 0 .and. room < needs%workspace .and. policy%mode /= report_policy) then
            write(error_unit,'(*(g0))') 'Angular replay workspace deficit_B=',needs%workspace-room
            call fail_file_io('Contraction budget',0,'Insufficient workspace for angular replay')
        end if
        call apply_cache_grant(needs,remaining(room,needs%workspace))
    end subroutine
end module contraction_budget
