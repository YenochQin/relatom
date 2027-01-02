! Stage-local, process-private storage. Only the control thread may change ownership.
module radial_grid_factors
    use, intrinsic :: iso_fortran_env, only: int64, real64
    use grasp_parameters, only: max_radial_points
    use radial_grid_state, only: radial_point_count, radial_grid, radial_grid_derivative, &
        radial_derivative_over_radius, transformed_grid_step
    use hartree_yz_functions, only: invalidate_hartree_powers
    use relativistic_parameters, only: light_speed_generation
    use memory_arithmetic, only: checked_add, checked_product, aligned_size
    implicit none (type, external)
    private
    public :: invalidate_radial_grid, publish_radial_grid, invalidate_nuclear_potential, publish_nuclear_potential
    public :: common_minimum, refresh_factor_column, consume_factor_columns
    public :: radial_capacity, prepare_radial_grid_factors, release_radial_grid_factors, grid_factors_current
    public :: copy_factor_column, multiply_by_column, factor_storage_bytes

    integer(int64), protected, public :: grid_generation = 0, potential_generation = 0
    logical, protected, public :: grid_ready = .false., potential_ready = .false.

    type, public :: factor_account
        integer(int64) :: requested = 0, pending = 0, resident = 0, peak = 0
        integer(int64) :: attempts = 0, failures = 0, publications = 0, releases = 0
        integer :: columns = 0
    end type
    type(factor_account), protected, public :: factor_usage

    type :: storage
        ! Dense columns, no key array. Never expose an alias past a release.
        real(real64), allocatable :: values(:,:)
        integer(int64) :: grid = 0, potential = 0, light = 0, step = 0
        logical :: needs_potential = .false., needs_light = .false.
    end type
    type(storage) :: active
    integer(int64), parameter :: word = storage_size(0.0_real64,kind=int64)/8
    ! Include both descriptors during handoff, the account and generation metadata.
    integer(int64), parameter, public :: factor_overhead = (2*storage_size(active,kind=int64) + &
        storage_size(factor_usage,kind=int64) + 2*storage_size(grid_generation,kind=int64) + &
        2*storage_size(grid_ready,kind=int64))/8

    abstract interface
        subroutine column_builder(r, dr, dr_over_r, step, columns, success)
            import real64
            implicit none (type, external)
            real(real64), intent(in) :: r(2:), dr(2:), dr_over_r(2:), step
            real(real64), intent(out) :: columns(2:,:)
            logical, intent(out) :: success
        end subroutine
        subroutine common_minimum(value)
            implicit none (type, external)
            integer, intent(inout) :: value
        end subroutine
    end interface
contains
    subroutine invalidate_radial_grid()
        call release_radial_grid_factors()
        call invalidate_hartree_powers()
        call invalidate_nuclear_potential()
        grid_ready = .false.
        grid_generation = checked_add(grid_generation,1_int64)
        if (grid_generation < 0) error stop "Radial grid generation exhausted"
    end subroutine

    ! Manual grids use the same invalidate/write/publish sequence as generated grids.
    subroutine publish_radial_grid()
        if (grid_ready) error stop "Invalidate the radial grid before replacement"
        if (radial_point_count < 1 .or. radial_point_count > max_radial_points) error stop "Invalid radial grid length"
        grid_ready = .true.
    end subroutine

    subroutine invalidate_nuclear_potential()
        if (active%needs_potential) call release_radial_grid_factors()
        potential_ready = .false.
        potential_generation = checked_add(potential_generation,1_int64)
        if (potential_generation < 0) error stop "Nuclear potential generation exhausted"
    end subroutine

    subroutine publish_nuclear_potential()
        potential_ready = .true.
    end subroutine

    pure integer(int64) function factor_storage_bytes(points, columns) result(bytes)
        integer, intent(in) :: points, columns
        integer(int64) :: column_bytes

        if (points < 2 .or. columns < 1) then
            bytes = 0
            return
        end if
        column_bytes = aligned_size(checked_product(int(points-1,int64),word),word)
        bytes = checked_add(aligned_size(factor_overhead,word),checked_product(column_bytes,int(columns,int64)))
    end function

    pure integer function radial_capacity(points, demand, limit, occupied) result(count)
        integer, intent(in) :: points, demand
        integer(int64), intent(in) :: limit, occupied
        integer(int64) :: fixed, stride

        count = 0
        if (points < 2 .or. points > max_radial_points .or. demand <= 0) return
        fixed = checked_add(occupied,aligned_size(factor_overhead,word))
        if (fixed < 0 .or. limit <= fixed) return
        stride = aligned_size(checked_product(int(points-1,int64),word),word)
        if (stride <= 0) return
        count = int(min(int(demand,int64),(limit-fixed)/stride))
    end function

    ! Limit is a build-specific ceiling, not a grant from the memory ledger.
    ! All ranks must enter at the same stage boundary, including ranks with zero demand.
    subroutine prepare_radial_grid_factors(demand, limit, occupied, build, agree, needs_potential, needs_light)
        integer, intent(in) :: demand
        integer(int64), intent(in) :: limit, occupied
        procedure(column_builder), optional :: build
        procedure(common_minimum), optional :: agree
        logical, optional, intent(in) :: needs_potential, needs_light
        type(storage) :: candidate
        integer :: count, n, status, success
        logical :: complete

        call release_radial_grid_factors()
        if (.not.grid_ready) error stop "Prepare requires a published radial grid"
        if (demand < 0 .or. limit < 0 .or. occupied < 0) error stop "Invalid radial storage request"
        if (demand > 0 .and. .not.present(build)) error stop "Missing radial column builder"
        if (present(needs_potential)) candidate%needs_potential = needs_potential
        if (present(needs_light)) candidate%needs_light = needs_light
        if (candidate%needs_potential .and. .not.potential_ready) error stop "Unpublished nuclear potential"
        if (candidate%needs_light .and. light_speed_generation == 0) error stop "Unset light speed"

        n = radial_point_count
        factor_usage%requested = factor_storage_bytes(n,demand)
        count = radial_capacity(n,demand,limit,occupied)
        if (present(agree)) call agree(count)
        if (count == 0) return

        factor_usage%attempts = factor_usage%attempts+1
        factor_usage%pending = factor_storage_bytes(n,count)
        allocate(candidate%values(2:n,count),stat=status)
        complete = .false.
        if (status == 0) then
            factor_usage%peak = max(factor_usage%peak,factor_usage%pending)
            call build(radial_grid(2:n),radial_grid_derivative(2:n),radial_derivative_over_radius(2:n), &
                transformed_grid_step,candidate%values,complete)
        end if
        success = merge(1,0,complete)
        if (present(agree)) call agree(success)
        if (success == 0) then
            if (allocated(candidate%values)) deallocate(candidate%values)
            factor_usage%failures = factor_usage%failures+1
            factor_usage%pending = 0
            return
        end if

        call move_alloc(candidate%values,active%values)
        active%grid = grid_generation
        active%step = transfer(transformed_grid_step,0_int64)
        active%potential = potential_generation
        active%light = light_speed_generation
        active%needs_potential = candidate%needs_potential
        active%needs_light = candidate%needs_light
        factor_usage%resident = factor_usage%pending
        factor_usage%pending = 0
        factor_usage%publications = factor_usage%publications+1
        factor_usage%columns = count
    end subroutine

    logical function grid_factors_current() result(current)
        current = grid_ready .and. allocated(active%values) .and. active%grid == grid_generation
        if (.not.current) return
        current = size(active%values,1) == radial_point_count-1 .and. active%step == transfer(transformed_grid_step,0_int64)
        if (active%needs_potential) current = current .and. potential_ready .and. active%potential == potential_generation
        if (active%needs_light) current = current .and. active%light == light_speed_generation
    end function

    ! Scale the accumulated prefix and constant tail without copying the
    ! column or letting a pointer outlive the current grid publication.
    subroutine multiply_by_column(index,values,last,tail,hit)
        integer, intent(in) :: index,last
        real(real64), intent(inout) :: values(2:)
        real(real64), intent(in) :: tail
        logical, intent(out) :: hit
        integer :: n

        hit = grid_factors_current() .and. index >= 1 .and. index <= factor_usage%columns
        if (.not.hit) return
        n = radial_point_count
        if (ubound(values,1) /= n .or. last < 1 .or. last > n) error stop "Radial factor extent mismatch"
        values(2:last) = values(2:last)*active%values(2:last,index)
        if (last < n) values(last+1:n) = tail*active%values(last+1:n,index)
    end subroutine multiply_by_column

    ! Leave the caller's original-formula result intact on a miss.
    subroutine copy_factor_column(index, values, hit)
        integer, intent(in) :: index
        real(real64), intent(inout) :: values(2:)
        logical, intent(out) :: hit

        hit = grid_factors_current() .and. index >= 1 .and. index <= factor_usage%columns
        if (.not.hit) return
        if (size(values) /= size(active%values,1)) error stop "Radial factor extent mismatch"
        values = active%values(:,index)
    end subroutine

    ! Only the owner refreshes a reserved column. It must invalidate its own
    ! dependency stamp first and publish it only on collective success.
    subroutine refresh_factor_column(index,fill,success,agree)
        integer, intent(in) :: index
        logical, intent(out) :: success
        procedure(common_minimum), optional :: agree
        interface
            subroutine fill(values,ok)
                import real64
                implicit none (type, external)
                real(real64), intent(out) :: values(2:)
                logical, intent(out) :: ok
            end subroutine
        end interface
        integer :: ready

        if (.not.grid_factors_current() .or. index < 1 .or. index > factor_usage%columns) &
            error stop "Invalid radial column refresh"
        call fill(active%values(:,index),success)
        ready = merge(1,0,success)
        if (present(agree)) call agree(ready)
        success = ready == 1
    end subroutine

    ! A read-only view lives for one synchronous call. No pointers survive release.
    subroutine consume_factor_columns(count,consume)
        integer, intent(in) :: count
        interface
            subroutine consume(columns)
                import real64
                implicit none (type, external)
                real(real64), contiguous, optional, intent(in) :: columns(2:,:)
            end subroutine
        end interface

        if (count == 0) then
            call consume()
        else
            if (.not.grid_factors_current() .or. count < 0 .or. count > factor_usage%columns) &
                error stop "Invalid radial factor view"
            call consume(active%values(:,:count))
        end if
    end subroutine

    subroutine release_radial_grid_factors()
        if (allocated(active%values)) then
            deallocate(active%values)
            factor_usage%releases = factor_usage%releases+1
        end if
        active%needs_potential = .false.
        active%needs_light = .false.
        factor_usage%columns = 0
        factor_usage%resident = 0
    end subroutine
end module radial_grid_factors
