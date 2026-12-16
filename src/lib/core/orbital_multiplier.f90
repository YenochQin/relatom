! Cross projections of two varied orbitals, before summing rank-local potentials.
module orbital_multiplier
    use, intrinsic :: iso_fortran_env, only: real64
    implicit none (type, external)
    private
    public :: varied_pair_multiplier
contains
    real(real64) function varied_pair_multiplier(a,b,qa,qb,ya,yb,xpa,xpb,xqa,xqb,processes) result(value)
        use scf_policy, only: difference_weight
        use one_electron_radial_integral, only: integrate_one_electron_radial
        use radial_quadrature, only: integrate_radial_grid
        use radial_quadrature_workspace, only: integration_last_index, radial_workspace_a
        use radial_wavefunctions, only: orbitals => current_radial_orbitals
        use radial_grid_state, only: radial_derivative_over_radius
        use atomic_calculation_state, only: speed_of_light_au
        integer, intent(in) :: a,b,processes
        real(real64), intent(in) :: qa,qb,ya(:),yb(:),xpa(:),xpb(:),xqa(:),xqb(:)
        real(real64) :: weight, kinetic, projection, sign_b
        integer :: i, branch

        if (min(qa,qb) <= 0.0_real64) error stop "SCF multiplier requires positive varied occupations"
        weight = difference_weight(qa,qb)
        value = 0.0_real64
        ! Evaluate the projections separately. The fitted origin contribution
        ! need not be linear in the integrand.
        do branch = 1,2
            if (branch == 1 .and. weight <= 0.0_real64) cycle
            if (branch == 2 .and. weight >= 1.0_real64) cycle
            sign_b = merge(-1.0_real64,1.0_real64,branch == 1)
            radial_workspace_a(1) = 0.0_real64
            associate(p => orbitals%large_components, q => orbitals%small_components)
                do i=2,integration_last_index
                    radial_workspace_a(i) = radial_derivative_over_radius(i)*( &
                        (p(i,b)*xqa(i)-q(i,b)*xpa(i)+sign_b*p(i,a)*xqb(i)-sign_b*q(i,a)*xpb(i))*speed_of_light_au &
                        + (ya(i)+sign_b*yb(i))*(p(i,b)*p(i,a)+q(i,b)*q(i,a)))
                end do
            end associate
            call integrate_radial_grid(projection)
            if (branch == 1) then
                value = weight*(projection/(1.0_real64/qa-1.0_real64/qb))
            else
                ! K is replicated. Its total contribution across ranks must be exactly -2K.
                kinetic = integrate_one_electron_radial(b,a,1)
                value = value + (1.0_real64-weight)*((projection-2.0_real64*kinetic/processes)/(1.0_real64/qa+1.0_real64/qb))
            end if
        end do
    end function varied_pair_multiplier
end module orbital_multiplier
