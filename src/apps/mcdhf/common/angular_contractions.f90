! One rank-local table per density epoch. No orbital weights or radial
! integrals enter the table: both can change between potential requests.
module angular_contractions
    use iso_fortran_env, only: int64, real64
    use angular_solver_input, only: angular_input
    use angular_group_operations, only: group_window, contract_channel, channel_report, wall_clock
    use sparse_density, only: block_density, cache_budget, configure_density, report_fallback
    use contraction_budget, only: cache_requirements, measure_cache, plan_serial_cache, parallel_cache, &
        report_cache, policy, allocate_group_storage, density_bytes, cache_local_ranks
    use memory_settings, only: report_policy, observed_room, growth_room
    use memory_snapshot, only: observation
    use memory_budget, only: mib, unknown
    use input_error_handling, only: fail_file_io
    use grasp_parameters, only: orbital_index_radix
    use orbital_csf_basis, only: orbital_count
    use fixed_orbital_flags, only: is_orbital_fixed
    use orbital_lagrange_multipliers, only: lagrange_multiplier_count, lagrange_orbital_pair_labels
    implicit none (type, external)
    private
    public :: release_contractions, prepare_group_table, density_epoch, begin_density_epoch, reset_density_epochs
    public :: contraction_bounds, contracted_labels, contracted_values, on_demand, demand_capacity
    public :: table_bytes, density_peak_bytes, workspace_peak_bytes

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
    subroutine release_contractions()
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
    end subroutine

    subroutine reset_density_epochs(parallel)
        logical, optional, intent(in) :: parallel
        call release_contractions()
        call configure_density(parallel)
        density_epoch = 0
    end subroutine

    subroutine begin_density_epoch()
        call release_contractions()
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
                if (all(covered .eqv. required)) return
            end if
            call release_contractions()
        end if

        blocks = size(angular_input%file%blocks)
        call measure_cache(read_capacity,needs)
        if (.not. parallel_cache) call plan_serial_cache(needs)
        last_channel = 32+angular_input%file%header%max_multipole_rank
        n = min(read_capacity,angular_input%file%header%segment_capacity)
        demand_capacity = n
        success = .false.
        if (needs%table <= cache_budget) then
            ! The decoding window is mandatory and takes precedence over the table.
            allocate(window%positions(n),window%values(n),stat=status)
            if (status /= 0) call fail_file_io("Prepare angular contractions",status,"Cannot allocate minimum window")
            call allocate_group_storage(needs,contracted_labels,contracted_values,group_bounds,success)
        end if
        if (.not. success) then
            call release_contractions()
            call report_fallback(0,"group table to on-demand replay",needs%table,cache_budget)
            if (report_cache) then
                block
                    use iso_fortran_env, only: error_unit
                    write(error_unit,'(*(g0))') 'memory stage=density rank=',angular_input%file%header%rank, &
                        ' epoch=',density_epoch,' block=0 mode=replay mapped=F table_B=0 optional_B=0 source=', &
                        trim(merge('allocation_failed','rank_limit       ',needs%table <= cache_budget))
                end block
            end if
            on_demand = .true.
            covered = required
            cached_eol = eol
            return
        end if
        workspace_peak_bytes = needs%peak
        table_bytes = needs%table

        ! Each block returns its entire optional allowance at the end of the scan.
        do block = 1,blocks
            block
                type(block_density) :: density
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
    end subroutine

    subroutine report_block(block,density,mapped,room,available)
        use iso_fortran_env, only: error_unit
        integer, intent(in) :: block
        type(block_density), intent(in) :: density
        logical, intent(in) :: mapped
        integer(int64), intent(in) :: room,available
        write(error_unit,'(*(g0))') 'memory stage=density rank=',angular_input%file%header%rank, &
            ' epoch=',density_epoch,' block=',block,' mode=',trim(density%mode),' mapped=',mapped, &
            ' table_B=',table_bytes,' optional_B=',density%bytes,' evaluations=',density%evaluations,' hits=',density%hits, &
            ' budget_B=',cache_budget,' pressure_room_B=',trim(observation(room)),' available_B=',available, &
            ' block_density_B=',trim(observation(density_bytes(angular_input%current%sparse_positions))), &
            ' local_ranks=',cache_local_ranks
    end subroutine
end module angular_contractions
