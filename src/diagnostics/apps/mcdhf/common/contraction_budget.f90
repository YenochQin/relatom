! Private cache demand for a complete density epoch. One block's scratch is live.
module contraction_budget
    use iso_fortran_env, only: int64, real64, error_unit
    use memory_settings, only: memory_policy, read_memory_policy, report_policy, auto_policy, observed_room, &
        memory_report_mode
    use memory_budget, only: remaining, mib, unlimited
    use memory_ledger, only: memory_object
    use memory_snapshot, only: observation
    use angular_solver_input, only: angular_input
    use contraction_requirements, only: cache_requirements, cache_requirements_for
    use potential_group_index, only: configure_potential_index
    use angular_reader_memory, only: reader_arrays
    use input_error_handling, only: fail_file_io
    implicit none (type, external)
    private
    public :: allocate_group_storage,cache_requirements
    public :: configure_density, measure_cache, apply_cache_grant, plan_serial_cache
    type(memory_policy), public, protected :: policy
    integer, public, protected :: cache_local_ranks=1
    integer(int64), public, protected :: cache_budget=0
    character(8), public, protected :: density_policy='block'
    logical, public, protected :: parallel_cache=.false., report_cache=.false.
contains
    subroutine configure_density(parallel)
        use application_config, only: cfg_text
        logical, optional, intent(in) :: parallel

        cache_local_ranks = 1
        parallel_cache = .false.
        if (present(parallel)) parallel_cache = parallel
        call configure_potential_index()
        policy = read_memory_policy('RELATOM_CONTRACTION_MIB',.true.)
        density_policy = cfg_text("density_mode","block")
        report_cache = memory_report_mode() > 0
        cache_budget = policy%cap
        if (cache_budget == unlimited) cache_budget = merge(0_int64,64*mib,policy%mode == auto_policy)
    end subroutine

    subroutine measure_cache(needs,required)
        type(cache_requirements), intent(out) :: needs
        logical, optional, intent(in) :: required(:)
        call cache_requirements_for(policy,density_policy,needs,required)
    end subroutine

    ! Allocate only the full table. A partial allocation cannot become a cache hit.
    subroutine allocate_group_storage(needs,labels,values,bounds,success,storage)
        type(cache_requirements), intent(in) :: needs
        integer, allocatable, intent(out) :: labels(:)
        real(real64), allocatable, intent(out) :: values(:)
        integer(int64), allocatable, intent(out) :: bounds(:,:,:)
        logical, intent(out) :: success
        type(memory_object), optional, intent(out) :: storage
        integer :: last_channel,blocks,status
        success = .false.
        if (needs%table > cache_budget) return
        last_channel = 32+angular_input%file%header%max_multipole_rank
        blocks = size(angular_input%file%blocks)
        if (present(storage)) call storage%request('group_table',angular_input%file%header%rank,0,needs%table)
        allocate(labels(needs%groups),values(needs%groups),bounds(2,31:last_channel,blocks),stat=status)
        success = status == 0
        if (success) then
            if (present(storage)) call storage%acquire(status,12*size(labels,kind=int64)+8*size(bounds,kind=int64), &
                promised=8*size(bounds,kind=int64))
            return
        end if
        if (allocated(labels)) deallocate(labels)
        if (allocated(values)) deallocate(values)
        if (allocated(bounds)) deallocate(bounds)
        if (present(storage)) call storage%acquire(status)
    end subroutine

    subroutine apply_cache_grant(needs,grant,source,shared_ranks)
        type(cache_requirements), intent(in) :: needs
        integer(int64), intent(in) :: grant
        character(*), intent(in) :: source
        integer, optional, intent(in) :: shared_ranks
        if (present(shared_ranks)) cache_local_ranks = shared_ranks
        if (policy%mode /= report_policy) then
            ! Replay needs no elastic storage and is safe for unknown allowances.
            cache_budget = max(0_int64,min(needs%demand,grant))
        end if
        if (memory_report_mode() == 2) write(error_unit,'(*(g0))') 'memory stage=replay_model rank=', &
            angular_input%file%header%rank,' workspace_B=',needs%workspace,' reader_arrays_B=',reader_arrays()
        if (report_cache) write(error_unit,'(*(g0))') 'memory stage=contraction rank=',angular_input%file%header%rank, &
            ' workspace_B=',needs%workspace,' table_B=',needs%table,' demand_B=',needs%demand, &
            ' grant_B=',trim(observation(grant)),' applied_B=',cache_budget,' source=',trim(source), &
            ' local_ranks=',cache_local_ranks
    end subroutine

    subroutine plan_serial_cache(needs)
        type(cache_requirements), intent(in) :: needs
        integer(int64) :: room
        character(24) :: source
        if (allocated(angular_input%resident)) then
            ! Serial input is already in memory. Honor explicit table limits without
            ! depending on Linux node telemetry or re-reading the angular file.
            call apply_cache_grant(needs,needs%demand,"resident")
            return
        end if
        if (policy%mode == report_policy .and. .not. report_cache) return
        if (policy%mode == auto_policy) then
            room = observed_room(source=source,operation='contraction',block=0, &
                cache_workspace=needs%workspace,mandatory=needs%workspace)
        else
            room = observed_room(source=source,operation='contraction',block=0,mandatory=needs%workspace)
        end if
        if (room >= 0 .and. room < needs%workspace .and. policy%mode /= report_policy) then
            write(error_unit,'(*(g0))') 'Angular replay workspace deficit_B=',needs%workspace-room
            call fail_file_io('Contraction budget',0,'Insufficient workspace for angular replay')
        end if
        call apply_cache_grant(needs,remaining(room,needs%workspace),source)
    end subroutine
end module contraction_budget
