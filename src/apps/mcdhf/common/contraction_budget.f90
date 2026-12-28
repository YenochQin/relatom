! Private cache demand for a complete density epoch. One block's scratch is live.
module contraction_budget
    use iso_fortran_env, only: int64, real64, error_unit
    use memory_settings, only: memory_policy, read_memory_policy, report_policy, auto_policy, observed_room, &
        memory_report_mode
    use memory_budget, only: checked_add, checked_product, remaining, mib, unlimited
    use memory_ledger, only: memory_object
    use memory_snapshot, only: observation
    use angular_solver_input, only: angular_input
    use grasp_parameters, only: max_orbitals
    use fixed_orbital_flags, only: is_orbital_fixed
    use potential_group_index, only: configure_potential_index, index_demand, index_mode
    use angular_reader_memory, only: reader_layout,measure_reader,reader_arrays
    use input_error_handling, only: fail_file_io
    implicit none (type, external)
    private
    public :: allocate_group_storage
    public :: configure_density, measure_cache, apply_cache_grant, plan_serial_cache
    type, public :: cache_requirements
        integer(int64) :: groups=0, table=0, workspace=0, peak=0, demand=0
    end type
    type(memory_policy), public, protected :: policy
    integer, public, protected :: cache_local_ranks=1
    integer(int64), public, protected :: cache_budget=0
    character(8), public, protected :: density_policy='block'
    logical, public, protected :: parallel_cache=.false., report_cache=.false.
contains
    subroutine configure_density(parallel)
        logical, optional, intent(in) :: parallel
        character(32) :: value
        integer :: status

        cache_local_ranks = 1
        parallel_cache = .false.
        if (present(parallel)) parallel_cache = parallel
        call configure_potential_index()
        policy = read_memory_policy('RELATOM_CONTRACTION_MIB',.true.)
        call get_environment_variable('RELATOM_DENSITY_MODE',value,status=status)
        if (status == 1) value = 'block'
        if ((status /= 0 .and. status /= 1) .or. (value /= 'direct' .and. value /= 'block')) &
            call fail_file_io('RELATOM_DENSITY_MODE',status,'Expected block or direct')
        density_policy = trim(value)
        report_cache = memory_report_mode() > 0
        cache_budget = policy%cap
        if (cache_budget == unlimited) cache_budget = merge(0_int64,64*mib,policy%mode == auto_policy)
    end subroutine

    subroutine measure_cache(read_capacity,needs,required)
        integer, intent(in) :: read_capacity
        type(cache_requirements), intent(out) :: needs
        logical, optional, intent(in) :: required(:)
        integer :: block,orbitals,columns
        integer(int64) :: channels,masks,optional_peak,extra
        type(reader_layout) :: layout
        if (read_capacity < 1) call fail_file_io('Contraction budget',0,'Invalid read window')
        associate(h=>angular_input%file%header)
            channels = h%max_multipole_rank+2
            masks = 2_int64*h%orbital_count*(storage_size(.true.)/8)
        end associate
        ! The reader model includes any resident blocks and the current scratch space.
        do block = 1,size(angular_input%file%blocks)
            associate(b=>angular_input%file%blocks(block))
                needs%groups = checked_add(needs%groups,b%group_count)
                layout = measure_reader(block)
                if (density_policy == "direct") layout%contraction_work = layout%assembly_work+8*b%group_count
                needs%peak = max(needs%peak,layout%decode,layout%arrays+layout%contraction_work)
            end associate
        end do
        needs%workspace = checked_add(remaining(needs%peak,reader_arrays()),masks)
        needs%peak = checked_add(needs%peak,masks)
        optional_peak = 0
        needs%table = checked_add(checked_product(12_int64,needs%groups), &
            checked_product(16*channels,size(angular_input%file%blocks,kind=int64)))
        ! Indexes are built after the last block's temporary density has been released.
        ! Serial requests know the exact coverage. MPI plans before individual requests.
        if (index_mode/="scan" .and. needs%groups>0) then
            if (angular_input%file%header%orbital_count<1 .or. angular_input%file%header%orbital_count>max_orbitals) &
                call fail_file_io("Contraction budget",0,"Invalid orbital count for potential index")
            orbitals=int(angular_input%file%header%orbital_count)
            if (present(required)) then
                columns = count(required)
            else
                columns = max(1,count(.not.is_orbital_fixed(:orbitals)))
            end if
            extra=index_demand(needs%groups,orbitals,columns)
            if (extra>=0) optional_peak=max(optional_peak,extra)
        end if
        needs%demand = checked_add(needs%table,optional_peak)
        if (min(needs%demand,needs%workspace) < 0) call fail_file_io('Contraction budget',0,'Byte count overflow')
        if (policy%cap /= unlimited) needs%demand = min(needs%demand,policy%cap)
        if (policy%mode /= auto_policy .and. policy%cap == unlimited) needs%demand = min(needs%demand,64*mib)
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
