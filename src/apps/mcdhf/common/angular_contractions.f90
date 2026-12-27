! One rank-local table per density epoch. No orbital weights or radial
! integrals enter the table: both can change between potential requests.
module angular_contractions
    use iso_fortran_env, only: int64, real64, error_unit
    use angular_solver_input, only: angular_input
    use angular_group_operations, only: group_window, contract_channel, channel_report, wall_clock
    use angular_group_operations, only: scan_window_block,window_result
    use sparse_density, only: block_density, cache_budget, configure_density, report_fallback
    use contraction_budget, only: cache_requirements, measure_cache, plan_serial_cache, parallel_cache, &
        report_cache, policy, allocate_group_storage, density_bytes, cache_local_ranks
    use memory_settings, only: report_policy, observed_room, growth_room, memory_report_mode, report_memory_boundary
    use memory_snapshot, only: observation
    use memory_budget, only: mib, unknown
    use input_error_handling, only: fail_file_io
    use grasp_parameters, only: orbital_index_radix,max_orbitals
    use orbital_csf_basis, only: orbital_count
    use fixed_orbital_flags, only: is_orbital_fixed
    use orbital_lagrange_multipliers, only: lagrange_multiplier_count, lagrange_orbital_pair_labels
    implicit none (type, external)
    private
    public :: release_contractions, prepare_group_table, density_epoch, begin_density_epoch, reset_density_epochs
    public :: contraction_bounds, contracted_labels, contracted_values, on_demand, demand_capacity
    public :: table_bytes, density_peak_bytes, workspace_peak_bytes

    ! One observation lifetime per exact coverage set. A cached decision
    ! to replay is not a table hit, and phase probes always bypass the table.
    type, public :: scan_sample
        integer(int64) :: ticks=0, sparse=0, directory=0, payload=0, reads=0
    end type
    type :: lifetime
        integer(int64) :: requests=0, hits=0, replays=0, probes=0, uses=0, stored=0
        logical :: hit_orbitals(max_orbitals)=.false.
    end type
    type(lifetime) :: usage
    logical :: detail=.false.
    integer(int64) :: generation=0
    public :: begin_scan,finish_scan

    integer, allocatable, protected :: contracted_labels(:)
    real(real64), allocatable, protected :: contracted_values(:)
    integer(int64), protected :: density_epoch = 0
    integer(int64), allocatable :: group_bounds(:,:,:)
    logical, allocatable :: covered(:)
    logical :: cached_eol
    logical, protected :: on_demand = .false.
    integer, protected :: demand_capacity = 0
    integer(int64), protected :: workspace_peak_bytes = 0
    integer(int64), protected :: table_bytes = 0, density_peak_bytes = 0
contains
    subroutine begin_scan(sample)
        type(scan_sample), intent(out) :: sample
        if (.not. detail) return
        sample%sparse = angular_input%sparse_bytes
        sample%directory = angular_input%directory_bytes
        sample%payload = angular_input%payload_bytes
        sample%reads = angular_input%reads
        call system_clock(sample%ticks)
    end subroutine

    subroutine finish_scan(sample,orbital,operation)
        type(scan_sample), intent(in) :: sample
        integer, intent(in) :: orbital
        character(*), intent(in) :: operation
        integer(int64) :: now,rate,maximum,elapsed
        if (.not. detail) return
        call system_clock(now,rate,maximum)
        elapsed = now-sample%ticks
        if (now < sample%ticks) elapsed = (maximum-sample%ticks)+now+1
        select case(operation)
        case("phase")
            usage%probes = usage%probes+1
        case("replay")
            usage%replays = usage%replays+1
        case("table")
            usage%uses = usage%uses+1
        end select
        write(error_unit,'(*(g0))') 'memory stage=cache_scan rank=',angular_input%file%header%rank, &
            ' epoch=',density_epoch,' generation=',generation,' operation=',operation,' orbital=',orbital, &
            ' sparse_B=',angular_input%sparse_bytes-sample%sparse,' directory_B=',angular_input%directory_bytes-sample%directory, &
            ' payload_B=',angular_input%payload_bytes-sample%payload,' reads=',angular_input%reads-sample%reads, &
            ' elapsed_ticks=',elapsed,' ticks_per_s=',rate
    end subroutine

    subroutine release_contractions(reason)
        character(*), optional, intent(in) :: reason
        character(24) :: cause
        integer(int64) :: used
        logical :: report
        report = detail .and. allocated(covered)
        if (report) then
            cause = 'release'
            if (present(reason)) cause = reason
            used = 0
            if (allocated(group_bounds)) used = 8*size(group_bounds,kind=int64)+12*usage%stored
            write(error_unit,'(*(g0))') 'memory stage=cache_lifetime rank=',angular_input%file%header%rank, &
                ' epoch=',density_epoch,' generation=',generation,' mode=',merge('EOL','EAL',cached_eol), &
                ' source=',trim(cause),' covered=',count(covered),' requests=',usage%requests, &
                ' hits=',usage%hits,' hit_orbitals=',count(usage%hit_orbitals),' builds=',merge(0,1,on_demand), &
                ' table_uses=',usage%uses,' replays=',usage%replays,' probes=',usage%probes,' table_B=',table_bytes, &
                ' used_B=',used,' window_B=',12_int64*demand_capacity,' optional_peak_B=',density_peak_bytes
        end if
        usage = lifetime()
        if (allocated(covered)) deallocate(covered)
        if (allocated(contracted_labels)) deallocate(contracted_labels)
        if (allocated(contracted_values)) deallocate(contracted_values)
        if (allocated(group_bounds)) deallocate(group_bounds)
        if (allocated(angular_input%column_by_position)) deallocate(angular_input%column_by_position)
        angular_input%column_map_attempted = .false.
        on_demand = .false.
        table_bytes = 0
        density_peak_bytes = 0
        workspace_peak_bytes = 0
        if (report) call report_memory_boundary("cache_released",angular_input%file%header%rank,0)
    end subroutine

    subroutine reset_density_epochs(parallel)
        logical, optional, intent(in) :: parallel
        call release_contractions("reset")
        call configure_density(parallel)
        detail = memory_report_mode() == 2
        generation = 0
        density_epoch = 0
    end subroutine

    subroutine begin_density_epoch()
        call release_contractions("epoch")
        density_epoch = density_epoch+1
    end subroutine

    subroutine contraction_bounds(block,channel,first,last)
        integer, intent(in) :: block,channel
        integer(int64), intent(out) :: first,last
        first = group_bounds(1,channel,block)
        last = group_bounds(2,channel,block)
    end subroutine

    subroutine prepare_group_table(eol,orbital,both_sides,read_capacity,clock,report,rebuilt,stored)
        logical, intent(in) :: eol,both_sides
        integer, intent(in) :: orbital,read_capacity
        procedure(wall_clock) :: clock
        procedure(channel_report) :: report
        logical, intent(out) :: rebuilt
        integer(int64), intent(out) :: stored
        type(group_window) :: window
        logical :: required(orbital_count),success
        integer :: i,pair,channel,block,status,n,last_channel,blocks
        integer(int64) :: available,room
        type(cache_requirements) :: needs
        type(scan_sample) :: sample

        ! Serial multipliers always evaluate both sides. MPI requests a
        ! frozen side only for the direct/exchange debug listings.
        if (orbital < 1 .or. orbital > orbital_count .or. orbital_count /= angular_input%file%header%orbital_count) &
            call fail_file_io("Prepare angular contractions",0,"Orbital outside angular basis")
        required = .not. is_orbital_fixed(:orbital_count)
        if (both_sides .and. associated(lagrange_orbital_pair_labels)) then
            do i = 1,lagrange_multiplier_count
                pair = lagrange_orbital_pair_labels(i)
                required(mod(pair,orbital_index_radix)) = .true.
                required(pair/orbital_index_radix) = .true.
            end do
        end if
        required(orbital) = .true.
        rebuilt = .false.
        stored = 0
        if (allocated(covered)) then
            if (size(covered) == orbital_count .and. (cached_eol .eqv. eol)) then
                if (all(covered .eqv. required)) then
                    if (detail) then
                        usage%requests = usage%requests+1
                        if (.not. on_demand) then
                            usage%hits = usage%hits+1
                            usage%hit_orbitals(orbital) = .true.
                        end if
                    end if
                    return
                end if
            end if
            if (cached_eol .neqv. eol) then
                call release_contractions("weight_mode")
            else
                call release_contractions("coverage")
            end if
        end if
        generation = generation+1
        if (detail) call report_memory_boundary("cache_request",angular_input%file%header%rank,0)

        blocks = size(angular_input%file%blocks)
        call measure_cache(read_capacity,needs)
        if (.not. parallel_cache) call plan_serial_cache(needs)
        last_channel = 32+angular_input%file%header%max_multipole_rank
        n = min(read_capacity,angular_input%file%header%segment_capacity)
        demand_capacity = n
        success = .false.
        if (needs%table <= cache_budget) then
            ! The decoding window is mandatory and takes precedence over the table.
            if (angular_input%file%header%order_kind==1) then
                allocate(window%positions(n),window%values(n),stat=status)
                if (status /= 0) call fail_file_io("Prepare angular contractions",status,"Cannot allocate minimum window")
            end if
            call allocate_group_storage(needs,contracted_labels,contracted_values,group_bounds,success)
        end if
        if (.not. success) then
            call release_contractions("rollback")
            usage%requests = 1
            call report_fallback(0,"group table to on-demand replay",needs%table,cache_budget)
            if (report_cache) then
                write(error_unit,'(*(g0))') 'memory stage=density rank=',angular_input%file%header%rank, &
                    ' epoch=',density_epoch,' generation=',generation, &
                    ' block=0 mode=replay mapped=F table_B=0 optional_B=0 source=', &
                    trim(merge('allocation_failed','rank_limit       ',needs%table <= cache_budget))
            end if
            on_demand = .true.
            covered = required
            cached_eol = eol
            return
        end if
        usage%requests = 1
        call begin_scan(sample)
        workspace_peak_bytes = needs%peak
        table_bytes = needs%table

        ! Each block returns its entire optional allowance at the end of the scan.
        do block = 1,blocks
            block
                type(block_density) :: density
                type(window_result) :: sums
                integer :: g
                if (angular_input%file%header%order_kind/=1) then
                    call scan_window_block(block,0,sums,clock,report,read_capacity,eol=eol,required=required)
                    associate(b=>angular_input%current)
                        do channel=31,last_channel
                            group_bounds(1,channel,block)=stored+1
                            do g=int(b%channel_offsets(channel-30))+1,int(b%channel_offsets(channel-29))
                                if (.not.sums%selected(g)) cycle
                                stored=stored+1
                                contracted_labels(stored)=b%labels(g)
                                contracted_values(stored)=sums%values(g)
                            end do
                            group_bounds(2,channel,block)=stored
                        end do
                    end associate
                    ! The slice is included in mandatory workspace, not the elastic density cache.
                    cycle
                end if
                available = cache_budget-table_bytes
                room = unknown
                if (policy%mode /= report_policy .and. available > mib) then
                    if (report_cache) then
                        room = observed_room(pressure=.true.,operation='density',block=block, &
                            rank=angular_input%file%header%rank,shared_ranks=cache_local_ranks)
                    else
                        room = growth_room(pressure=.true.,shared_ranks=cache_local_ranks)
                    end if
                    available = max(0_int64,min(available,room))
                end if
                do channel = 31,last_channel
                    group_bounds(1,channel,block) = stored+1
                    call contract_channel(block,channel,eol,required,contracted_labels,contracted_values,stored, &
                        window,density,available,clock,report)
                    group_bounds(2,channel,block) = stored
                end do
                density_peak_bytes = max(density_peak_bytes,density%bytes)
                if (report_cache) call report_block(block,density,allocated(window%columns),room,available)
                if (allocated(angular_input%column_by_position)) deallocate(angular_input%column_by_position)
                angular_input%column_map_attempted = .false.
                if (allocated(window%columns)) deallocate(window%columns)
            end block
        end do
        covered = required
        cached_eol = eol
        rebuilt = .true.
        usage%stored = stored
        call finish_scan(sample,orbital,"build")
        if (detail) call report_memory_boundary("table_ready",angular_input%file%header%rank,0)
    end subroutine

    subroutine report_block(block,density,mapped,room,available)
        integer, intent(in) :: block
        type(block_density), intent(in) :: density
        logical, intent(in) :: mapped
        integer(int64), intent(in) :: room,available
        write(error_unit,'(*(g0))') 'memory stage=density rank=',angular_input%file%header%rank, &
            ' epoch=',density_epoch,' generation=',generation, &
            ' block=',block,' mode=',trim(density%mode),' mapped=',mapped, &
            ' table_B=',table_bytes,' optional_B=',density%bytes,' evaluations=',density%evaluations,' hits=',density%hits, &
            ' budget_B=',cache_budget,' pressure_room_B=',trim(observation(room)),' available_B=',available, &
            ' block_density_B=',trim(observation(density_bytes(angular_input%current%sparse_positions))), &
            ' local_ranks=',cache_local_ranks
    end subroutine
end module angular_contractions
