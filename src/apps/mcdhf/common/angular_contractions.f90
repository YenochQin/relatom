! One rank-local table per density epoch. No orbital weights or radial
! integrals enter the table: both can change between potential requests.
module angular_contractions
    use iso_fortran_env, only: int64, real64
    use angular_solver_input, only: angular_input
    use angular_group_operations, only: scan_window_block, window_result
    use sparse_density, only: cache_budget, configure_density, report_fallback
    use contraction_budget, only: cache_requirements, measure_cache, plan_serial_cache, parallel_cache, &
        allocate_group_storage
    use input_error_handling, only: fail_file_io
    use orbital_csf_basis, only: orbital_count
    use contraction_groups, only: group_mask, pack_sums
    use potential_group_index, only: potential_index
    implicit none (type, external)
    private
    public :: release_contractions, prepare_group_table, begin_density_epoch, reset_density_epochs
    public :: contraction_bounds, contracted_labels, contracted_values, on_demand, demand_capacity

    type(potential_index), public :: replay_index
    integer, allocatable, protected :: contracted_labels(:)
    real(real64), allocatable, protected :: contracted_values(:)
    integer(int64), allocatable :: group_bounds(:,:,:)
    logical, allocatable :: covered(:)
    logical :: cached_eol
    logical, protected :: on_demand = .false.
    integer, protected :: demand_capacity = 0
contains
    subroutine release_contractions()
        call replay_index%clear()
        if (allocated(covered)) deallocate(covered)
        if (allocated(contracted_labels)) deallocate(contracted_labels)
        if (allocated(contracted_values)) deallocate(contracted_values)
        if (allocated(group_bounds)) deallocate(group_bounds)
        on_demand = .false.
    end subroutine

    subroutine reset_density_epochs(parallel)
        logical, optional, intent(in) :: parallel
        call release_contractions()
        call configure_density(parallel)
    end subroutine

    subroutine begin_density_epoch()
        call release_contractions()
    end subroutine

    subroutine contraction_bounds(block,channel,first,last)
        integer, intent(in) :: block,channel
        integer(int64), intent(out) :: first,last
        first = group_bounds(1,channel,block)
        last = group_bounds(2,channel,block)
    end subroutine

    subroutine prepare_group_table(eol,orbital,both_sides,read_capacity)
        logical, intent(in) :: eol,both_sides
        integer, intent(in) :: orbital,read_capacity
        integer(int64) :: stored
        logical :: required(orbital_count),success
        integer :: block,blocks
        type(cache_requirements) :: needs

        call group_mask(orbital,both_sides,required)
        stored = 0
        if (allocated(covered)) then
            if (size(covered) == orbital_count .and. (cached_eol .eqv. eol)) then
                if (all(covered .eqv. required)) then
                    return
                end if
            end if
            call release_contractions()
        end if

        blocks = size(angular_input%file%blocks)
        call measure_cache(needs,required)
        if (.not. parallel_cache) call plan_serial_cache(needs)
        demand_capacity = min(read_capacity,angular_input%file%header%segment_capacity)
        success = .false.
        if (needs%table <= cache_budget) then
            call allocate_group_storage(needs,contracted_labels,contracted_values,group_bounds,success)
            if (.not.success .and. allocated(angular_input%resident)) &
                call fail_file_io("Angular contractions",0,"Insufficient memory for serial group table")
        end if
        if (.not. success) then
            call release_contractions()
            call report_fallback(0,"group table to on-demand replay",needs%table,cache_budget)
            on_demand = .true.
            covered = required
            cached_eol = eol
            return
        end if

        ! Only the current block's window workspace is live while building the table.
        do block = 1,blocks
            block
                type(window_result) :: sums
                call scan_window_block(block,sums,read_capacity,eol=eol,required=required)
                call pack_sums(block,sums,stored,group_bounds,contracted_labels,contracted_values)
            end block
        end do
        covered = required
        cached_eol = eol
        call replay_index%build(contracted_labels,group_bounds,stored,required,cache_budget-needs%table)
    end subroutine
end module angular_contractions
