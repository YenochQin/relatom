! One rank-local table per density epoch. No orbital weights or radial
! integrals enter the table: both can change between potential requests.
module angular_contractions
    use iso_fortran_env, only: int64, real64
    use angular_solver_input, only: angular_input
    use angular_group_operations, only: group_window, contract_channel, channel_report, wall_clock
    use sparse_density, only: block_density, density_policy, cache_budget, configure_density, report_fallback
    use angular_reader, only: column_map_limit
    use input_error_handling, only: fail_file_io
    use grasp_parameters, only: orbital_index_radix
    use orbital_csf_basis, only: orbital_count
    use fixed_orbital_flags, only: is_orbital_fixed
    use orbital_lagrange_multipliers, only: lagrange_multiplier_count, lagrange_orbital_pair_labels
    implicit none (type, external)
    private
    public :: release_contractions, prepare_group_table, density_epoch, begin_density_epoch, reset_density_epochs
    public :: contraction_bounds, contracted_labels, contracted_values, on_demand, demand_capacity
    public :: table_bytes, density_peak_bytes

    integer, allocatable, protected :: contracted_labels(:)
    real(real64), allocatable, protected :: contracted_values(:)
    integer(int64), protected :: density_epoch = 0
    integer(int64), allocatable :: group_bounds(:,:,:)
    logical, allocatable :: covered(:)
    logical :: cached_eol
    logical, protected :: on_demand = .false.
    integer, protected :: demand_capacity = 0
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
    end subroutine

    subroutine reset_density_epochs()
        call release_contractions()
        call configure_density()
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
        logical :: required(orbital_count)
        integer :: i,pair,channel,block,status,n,last_channel,blocks
        integer(int64) :: groups,available,requested,map_bytes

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
        groups = sum(angular_input%file%blocks%group_count)
        last_channel = 32+angular_input%file%header%max_multipole_rank
        n = min(read_capacity,angular_input%file%header%segment_capacity)
        demand_capacity = n
        requested = 12*groups+16_int64*(last_channel-30)*blocks
        status = 0
        if (requested <= cache_budget) then
            allocate(contracted_labels(groups),contracted_values(groups),group_bounds(2,31:last_channel,blocks),stat=status)
        end if
        if (status /= 0 .or. requested > cache_budget) then
            call release_contractions()
            call report_fallback(0,"group table to on-demand replay",requested,cache_budget)
            on_demand = .true.
            covered = required
            cached_eol = eol
            return
        end if
        table_bytes = requested
        available = cache_budget-table_bytes
        allocate(window%positions(n),window%values(n),stat=status)
        if (status /= 0) call fail_file_io("Prepare angular contractions",status,"Cannot allocate minimum window")

        ! Keep E's reverse map for direct evaluation only when it fits.
        ! No two blocks' optional density arrays overlap.
        do block = 1,blocks
            block
                type(block_density) :: density
                map_bytes = 4*angular_input%file%blocks(block)%sparse_positions
                if (density_policy == "direct" .and. map_bytes > 0) then
                    if (map_bytes <= min(available,4*column_map_limit)) then
                        allocate(window%columns(n),stat=status)
                        if (status /= 0) call report_fallback(block,"column window to lookup",4_int64*n,available)
                    else
                        call report_fallback(block,"column map to lookup",map_bytes,min(available,4*column_map_limit))
                    end if
                end if
                do channel = 31,last_channel
                    group_bounds(1,channel,block) = stored+1
                    call contract_channel(block,channel,eol,required,contracted_labels,contracted_values,stored, &
                        window,density,available,clock,report)
                    group_bounds(2,channel,block) = stored
                end do
                density_peak_bytes = max(density_peak_bytes,density%bytes)
                if (allocated(angular_input%column_by_position)) then
                    density_peak_bytes = max(density_peak_bytes,map_bytes)
                    deallocate(angular_input%column_by_position)
                else if (angular_input%column_map_attempted) then
                    call report_fallback(block,"column map allocation failed, using lookup",map_bytes,available)
                end if
                angular_input%column_map_attempted = .false.
                if (allocated(window%columns)) deallocate(window%columns)
            end block
        end do
        covered = required
        cached_eol = eol
        rebuilt = .true.
    end subroutine
end module angular_contractions
