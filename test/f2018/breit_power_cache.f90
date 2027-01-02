! Compare direct column access with on-demand reciprocal multiplication on the same grid.
program breit_power_cache
    use, intrinsic :: iso_fortran_env, only: real64, int64
    use, intrinsic :: ieee_exceptions, only: ieee_get_flag, ieee_set_flag, ieee_underflow, ieee_overflow, ieee_invalid
    use grasp_parameters, only: max_radial_points, maximum_orbital_two_j
    use orbital_csf_basis, only: orbital_count, orbital_two_j, orbital_l
    use radial_grid_state, only: radial_point_count, radial_grid, radial_grid_derivative, transformed_grid_step
    use radial_stencil_weights, only: initialize_radial_stencil_weights
    use radial_quadrature_workspace, only: radial_workspace_a, radial_workspace_b, integration_last_index
    use radial_grid_factors, only: invalidate_radial_grid, publish_radial_grid, release_radial_grid_factors, &
        factor_usage, factor_storage_bytes
    use breit_radial_powers, only: prepare_breit_powers, load_breit_power, highest_breit_power
    use evaluate_breit_hartree_z_interface, only: evaluate_breit_hartree_z
    implicit none (type, external)

    integer, parameter :: n = max_radial_points, top = maximum_orbital_two_j
    integer, parameter :: ends(*) = [2,n-4,n-3,n-1,n]
    logical, parameter :: cold(2) = [.false.,.false.]
    integer(int64), parameter :: budget = 131072_int64
    real(real64) :: column(2:n), reference(n), x
    integer :: i, k, last, pass
    integer(int64) :: one
    logical :: hit, flags(3)

    orbital_count = 1
    orbital_l(1) = (top-1)/2
    orbital_two_j(1) = top
    if (highest_breit_power([.true.,.false.]) /= top) error stop "group 1 bound"
    if (highest_breit_power([.false.,.true.]) /= top) error stop "group 2 upper power"
    transformed_grid_step = 0.05_real64
    call initialize_radial_stencil_weights()
    one = factor_storage_bytes(n,1)+storage_size(0_int64)/8

    do pass = 1,2
        call invalidate_radial_grid()
        radial_point_count = n
        radial_grid = -1
        radial_grid(1) = 0
        do i = 2,n
            x = real(i-1,real64)/real(n,real64)
            radial_grid(i) = x*real(pass,real64)
            radial_grid_derivative(i) = 1+x
            radial_workspace_a(i) = 1/(1+x*x)
        end do
        call publish_radial_grid()
        call load_breit_power(1,column,hit)
        if (hit) error stop "stale grid"
        call prepare_breit_powers(.false.,cold,budget)
        if (factor_usage%columns /= 0) error stop "disabled Breit"
        call prepare_breit_powers(.true.,.not.cold,budget)
        if (factor_usage%columns /= 0) error stop "both groups installed"
        call prepare_breit_powers(.true.,cold,one-1)
        if (factor_usage%columns /= 0) error stop "one byte short"
        call prepare_breit_powers(.true.,cold,one)
        if (factor_usage%columns /= 1) error stop "one column"
        do k = 0,top
            call load_breit_power(k,column,hit)
            if (hit .neqv. (k == 1)) error stop "partial hit"
        end do
        do k = 0,top
            do last = 1,size(ends)
                integration_last_index = ends(last)
                call release_radial_grid_factors()
                call evaluate_breit_hartree_z(k)
                reference = radial_workspace_b(:n)
                call prepare_breit_powers(.true.,cold,max(budget,factor_storage_bytes(n,2*top)+8))
                call load_breit_power(k,column,hit)
                if (hit .neqv. (k > 0)) error stop "power coverage"
                if (hit) then
                    if (any(transfer(column,[0_int64]) /= transfer(radial_grid(2:n)**k,[0_int64]))) error stop "power bits"
                end if
                call evaluate_breit_hartree_z(k)
                if (any(transfer(reference,[0_int64]) /= transfer(radial_workspace_b(:n),[0_int64]))) error stop "Z bits"
            end do
        end do
    end do
    call check_hartree_orders()
    ! A risky unused high power must not trigger an exception during preparation.
    do pass = 1,3
        call invalidate_radial_grid()
        radial_grid(2:n) = 1
        if (pass == 1) radial_grid(2) = tiny(x)
        if (pass == 2) radial_grid(n) = huge(x)
        if (pass == 3) radial_grid(2) = 0
        call publish_radial_grid()
        call ieee_set_flag([ieee_underflow,ieee_overflow,ieee_invalid],.false.)
        call prepare_breit_powers(.true.,cold,budget)
        call ieee_get_flag([ieee_underflow,ieee_overflow,ieee_invalid],flags)
        if (any(flags) .or. factor_usage%columns > 2) error stop "unsafe speculative power"
    end do
    call release_radial_grid_factors()
    if (factor_usage%resident /= 0) error stop "power leak"
contains
    subroutine check_hartree_orders()
        use hartree_yz_functions, only: evaluate_hartree_yz_functions, rank_cached
        use radial_quadrature_weights, only: odd_interior_weight
        use radial_wavefunctions, only: w => current_radial_orbitals, allocate_radial_orbital_set
        integer :: order, status, point, sample
        real(real64) :: r, direct, from_product
        real(real64) :: powers(2:n)
        logical :: found

        ! A unit impulse at r(n)=1 makes Z(n-1) zero and isolates the outer Y
        ! factor at n-1. Unit weight exposes the exact rounding of r**k * r.
        call allocate_radial_orbital_set(w,1,status)
        if (status /= 0) error stop "Hartree impulse allocation"
        w%last_grid_index = n
        w%large_components = 0
        w%small_components = 0
        w%large_components(n,1) = 1
        odd_interior_weight = 1
        do sample = 1,9
            call invalidate_radial_grid()
            r = real(sample,real64)/10
            do point = 1,n-2
                radial_grid(point) = (point-1)*r/(n-2)
            end do
            radial_grid(n-1:n) = [r,1.0_real64]
            radial_grid_derivative(:n) = 1
            call publish_radial_grid()
            ! Alternate the two construction orders on grids of the same size.
            if (mod(sample,2) == 0) call evaluate_hartree_yz_functions(3,1,1)
            call prepare_breit_powers(.true.,cold,max(budget,factor_storage_bytes(n,2*top)+8))
            if (rank_cached(1)) error stop "Breit published incomplete Hartree state"
            do order = 1,top
                call evaluate_hartree_yz_functions(order,1,1)
                direct = r**order
                from_product = direct*r
                if (transfer(radial_workspace_b(n-1),0_int64) /= transfer(from_product,0_int64)) &
                    error stop "changed Hartree next-power rounding"
                call load_breit_power(order,powers,found)
                if (.not.found) error stop "missing direct power"
                if (transfer(powers(n-1),0_int64) /= transfer(direct,0_int64)) error stop "changed Breit power"
            end do
            call release_radial_grid_factors()
            call load_breit_power(1,powers,found)
            if (found .or. .not.all(rank_cached(1:top))) error stop "power lifetime"
        end do
        deallocate(w)
    end subroutine
end program breit_power_cache
