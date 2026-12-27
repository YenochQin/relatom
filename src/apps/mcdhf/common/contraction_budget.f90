! Private cache demand for a complete density epoch. Only one block is live.
module contraction_budget
    use iso_fortran_env, only: int64, real64, error_unit
    use memory_settings, only: memory_policy, read_memory_policy, report_policy, auto_policy, observed_room, &
        memory_report_mode
    use memory_budget, only: checked_add, checked_product, remaining, mib, unlimited
    use memory_snapshot, only: observation
    use angular_solver_input, only: angular_input
    use angular_reader_memory, only: reader_layout,measure_reader,reader_arrays
    use angular_sparse_storage, only: sparse_segment_length
    use input_error_handling, only: fail_file_io
    implicit none (type, external)
    private
    public :: allocate_group_storage
    public :: configure_density, measure_cache, apply_cache_grant, plan_serial_cache, density_bytes, map_bytes
    type, public :: cache_requirements
        integer(int64) :: shadow_workspace=0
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

    pure integer(int64) function density_bytes(positions) result(bytes)
        integer(int64), intent(in) :: positions
        integer(int64) :: words
        words = positions/64+merge(1,0,mod(positions,64_int64) /= 0)
        bytes = checked_product(8_int64,checked_add(positions,words))
    end function

    pure integer(int64) function map_bytes(positions,window) result(bytes)
        integer(int64), intent(in) :: positions,window
        bytes = checked_product(4_int64,checked_add(positions,window))
    end function

    subroutine measure_cache(read_capacity,needs)
        integer, intent(in) :: read_capacity
        type(cache_requirements), intent(out) :: needs
        integer :: block
        integer(int64) :: channels,n,structure,directory,segment,decode,optional_peak,window,extra
        integer(int64) :: resident,retained_segment,read_peak,masks,initial_segment
        type(reader_layout) :: layout
        if (read_capacity < 1) call fail_file_io('Contraction budget',0,'Invalid read window')
        associate(h=>angular_input%file%header)
            channels = h%max_multipole_rank+2
            n = min(read_capacity,h%segment_capacity)
            masks = 2_int64*h%orbital_count*(storage_size(.true.)/8)
        end associate
        if (angular_input%file%header%order_kind/=1) n=0 ! physical segment is in contraction_work
        resident = 0
        if (angular_input%block > 0) resident = angular_input%current%data_offset-angular_input%current%sparse_offset
        if (angular_input%file%header%order_kind/=1) resident=reader_arrays()
        retained_segment = 0
        if (allocated(angular_input%values)) retained_segment = 12*size(angular_input%values,kind=int64)
        initial_segment = retained_segment
        optional_peak = 0
        ! Keep the historical authorization as the control. The current
        ! trailing-directory model is reported independently below.
        do block = 1,size(angular_input%file%blocks)
            associate(b=>angular_input%file%blocks(block))
                needs%groups = checked_add(needs%groups,b%group_count)
                if (angular_input%file%header%order_kind/=1) then
                    layout=measure_reader(block)
                    if (density_policy=="direct") layout%contraction_work=layout%assembly_work+8*b%group_count
                    needs%peak=max(needs%peak,layout%decode,layout%arrays+layout%contraction_work)
                    cycle
                end if
                ! During decode the encoded region coexists with its arrays.
                structure = b%directory_offset-b%sparse_offset
                directory = b%data_offset-b%directory_offset
                segment = min(int(angular_input%file%header%segment_capacity,int64),b%contribution_count)
                decode = sparse_segment_length(segment)
                read_peak = max(2*structure,structure+2*directory)+retained_segment
                read_peak = max(read_peak,structure+directory+12*segment+decode)
                needs%peak = max(needs%peak,read_peak)
                retained_segment = max(retained_segment,12*segment)
                if (b%group_count == 0 .or. b%sparse_positions == 0) cycle
                window = min(n,b%contribution_count)
                extra = map_bytes(b%sparse_positions,window)
                if (density_policy == 'block') extra = max(extra,density_bytes(b%sparse_positions))
                optional_peak = max(optional_peak,extra)
            end associate
        end do
        needs%workspace = checked_add(remaining(needs%peak,resident+initial_segment),12*n+masks)
        if (memory_report_mode() == 2) then
            if (angular_input%file%header%order_kind/=1) then
                needs%shadow_workspace=needs%workspace
            else
                needs%shadow_workspace=replay_workspace(12*n+masks,initial_segment)
            end if
        end if
        needs%peak = checked_add(needs%peak,12*n+masks)
        needs%table = checked_add(checked_product(12_int64,needs%groups), &
            checked_product(16*channels,size(angular_input%file%blocks,kind=int64)))
        needs%demand = checked_add(needs%table,optional_peak)
        if (min(needs%demand,needs%workspace) < 0) call fail_file_io('Contraction budget',0,'Byte count overflow')
        if (policy%cap /= unlimited) needs%demand = min(needs%demand,policy%cap)
        if (policy%mode /= auto_policy .and. policy%cap == unlimited) needs%demand = min(needs%demand,64*mib)
    end subroutine

    ! Bound a complete scan. Skipped groups can leave a previous segment
    ! resident. The old segment is not live during a new segment decode.
    integer(int64) function replay_workspace(window,initial_segment) result(bytes)
        integer(int64), intent(in) :: window,initial_segment
        integer(int64) :: peak,retained,live
        type(reader_layout) :: layout
        integer :: block

        live = reader_arrays()+initial_segment
        peak = live
        retained = initial_segment
        do block = 1,size(angular_input%file%blocks)
            layout = measure_reader(block)
            if (layout%decode < 0) then
                bytes = layout%decode
                return
            end if
            if (block /= 1 .or. angular_input%block /= 1) peak = max(peak,layout%decode+retained)
            peak = max(peak,layout%arrays+layout%segment+layout%encoded)
            retained = max(retained,layout%segment)
        end do
        bytes = checked_add(window,remaining(peak,live))
    end function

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
        if (success) return
        if (allocated(labels)) deallocate(labels)
        if (allocated(values)) deallocate(values)
        if (allocated(bounds)) deallocate(bounds)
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
            angular_input%file%header%rank,' legacy_B=',needs%workspace, &
            ' modeled_B=',trim(observation(needs%shadow_workspace)),' reader_arrays_B=',reader_arrays()
        if (report_cache) write(error_unit,'(*(g0))') 'memory stage=contraction rank=',angular_input%file%header%rank, &
            ' workspace_B=',needs%workspace,' table_B=',needs%table,' demand_B=',needs%demand, &
            ' grant_B=',trim(observation(grant)),' applied_B=',cache_budget,' source=',trim(source), &
            ' local_ranks=',cache_local_ranks
    end subroutine

    subroutine plan_serial_cache(needs)
        type(cache_requirements), intent(in) :: needs
        integer(int64) :: room
        character(24) :: source
        if (policy%mode == report_policy .and. .not. report_cache) return
        if (policy%mode == auto_policy) then
            room = observed_room(source=source,operation='contraction',block=0, &
                cache_workspace=needs%workspace)
        else
            room = observed_room(source=source,operation='contraction',block=0)
        end if
        if (room >= 0 .and. room < needs%workspace .and. policy%mode /= report_policy) then
            write(error_unit,'(*(g0))') 'Angular replay workspace deficit_B=',needs%workspace-room
            call fail_file_io('Contraction budget',0,'Insufficient workspace for angular replay')
        end if
        call apply_cache_grant(needs,remaining(room,needs%workspace),source)
    end subroutine
end module contraction_budget
