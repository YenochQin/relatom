! SCF owns a grid column and an independently refreshable potential column.
module scf_radial_factors
    use, intrinsic :: iso_fortran_env, only: real64, int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use radial_grid_factors, only: common_minimum, grid_factors_current, factor_usage, potential_ready, &
        potential_generation, prepare_radial_grid_factors, refresh_factor_column, radial_capacity
    use relativistic_parameters, only: relativity, light_speed_generation
    use nuclear_potential_state, only: negative_radius_times_potential
    use radial_grid_state, only: radial_point_count
    implicit none (type, external)
    private
    public :: prepare_scf_factors, scf_factor_count

    integer(int64) :: publication = 0, potential = 0, light = 0
    integer(int64), parameter, public :: scf_factor_metadata = 3*storage_size(publication,kind=int64)/8
contains
    ! Conservative exponent margins keep both h*ratio and its reciprocal normal.
    ! Never speculate on a singular or extreme point outside the current orbital.
    subroutine build_grid(r,dr,ratio,step,columns,success)
        real(real64), intent(in) :: r(2:), dr(2:), ratio(2:), step
        real(real64), intent(out) :: columns(2:,:)
        logical, intent(out) :: success
        integer :: i, e

        success = .false.
        if (.not.ieee_is_finite(step)) return
        if (step <= 0) return
        do i = 2, ubound(ratio,1)
            if (.not.ieee_is_finite(ratio(i))) return
            if (ratio(i) <= 0) return
            e = exponent(step)+exponent(ratio(i))
            if (e < minexponent(step)+2 .or. e > maxexponent(step)-3) return
        end do
        columns(:,1) = 1.0_real64/(step*ratio)
        ! A second slot is reserved here and published only after its own check.
        if (size(columns,2) == 2) columns(:,2) = 0
        success = .true.
    end subroutine

    subroutine build_potential(values,success)
        real(real64), intent(out) :: values(2:)
        logical, intent(out) :: success
        integer :: i, e
        real(real64) :: v, c

        success = .false.
        if (.not.potential_ready .or. light_speed_generation == 0) return
        c = relativity%speed_of_light_au
        do i = 2, ubound(values,1)
            v = negative_radius_times_potential(i)
            if (.not.ieee_is_finite(v)) return
            if (v == 0) cycle
            e = exponent(v)-exponent(c)
            if (e < minexponent(c)+1 .or. e > maxexponent(c)-2) return
        end do
        values = negative_radius_times_potential(2:ubound(values,1))/c
        success = .true.
    end subroutine

    integer function scf_factor_count() result(count)
        count = 0
        if (publication == 0 .or. publication /= factor_usage%publications) return
        if (.not.grid_factors_current()) return
        count = 1
        if (factor_usage%columns == 2 .and. potential_ready .and. potential == potential_generation .and. &
            light == light_speed_generation .and. light /= 0) count = 2
    end function

    ! All ranks make the same decision here, before any potential or multiplier loop.
    subroutine prepare_scf_factors(limit,agree)
        integer(int64), intent(in) :: limit
        procedure(common_minimum), optional :: agree
        integer :: reuse, available
        logical :: success

        available = radial_capacity(radial_point_count,2,limit,scf_factor_metadata)
        reuse = scf_factor_count()
        if (factor_usage%columns /= available) reuse = 0
        if (present(agree)) call agree(reuse)
        if (reuse == 2) return
        if (reuse == 0) then
            publication = 0
            call prepare_radial_grid_factors(2,limit,scf_factor_metadata,build_grid,agree)
            if (factor_usage%columns == 0) return
            publication = factor_usage%publications
        end if
        if (factor_usage%columns < 2) return

        light = 0
        call refresh_factor_column(2,build_potential,success,agree)
        if (success) then
            potential = potential_generation
            light = light_speed_generation
        end if
    end subroutine
end module scf_radial_factors
