! Manufacture signed P,Q differences. No SCF input, Hamiltonian or orbital solver.
program eta_decomposition
    use iso_fortran_env, only: real64
    use ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use radial_grid_state, only: radial_point_count,radial_grid,radial_grid_derivative,transformed_grid_step
    use radial_stencil_weights, only: initialize_radial_stencil_weights
    use radial_quadrature_workspace, only: radial_workspace_a,integration_last_index
    use radial_quadrature, only: integrate_radial_grid, integrate_radial_grid_terms
    use scf_eta_decomposition, only: eta_measure, measure_eta, report_eta
    implicit none (type, external)
    real(real64), parameter :: cutoff=0.125_real64
    real(real64) :: saved(10,2),trial(10,2),total,reference,terms(10)
    type(eta_measure) :: m
    integer :: i,n

    radial_point_count = 10
    radial_grid(:10) = [(real(i-1,real64),i=1,10)]
    radial_grid_derivative(:10) = 1
    transformed_grid_step = 1
    call initialize_radial_stencil_weights
    do n=3,10
        ! Each panel offset, ordinary origin and nonintegrable prefix.
        integration_last_index = n
        radial_workspace_a(:n) = radial_grid(:n)**2
        call integrate_radial_grid(reference)
        call integrate_radial_grid_terms(total,terms(:n))
        call check(total,reference)
        call check(sum(terms(:n)),total)
        radial_workspace_a(:n) = 0
        radial_workspace_a(2:3) = [1.0_real64,0.25_real64]
        call integrate_radial_grid_terms(total,terms(:n))
        call check(sum(terms(:n)),total)
    end do
    integration_last_index = 7
    radial_workspace_a = -4
    saved = 0
    saved(2:6,1) = 1
    trial = saved
    trial(7,1) = cutoff/2
    trial(7,2) = -2*cutoff
    call measure_eta(saved,trial,6,cutoff,m)
    if (.not.m%valid.or.m%last_cut/=6.or.any(m%peak_outside/=7)) error stop "tail attribution"
    call check(m%interior,0.0_real64)
    call check(m%cut,0.0_real64)
    call check(m%tail**2,sum(trial(7,:)**2))
    call check(m%full,m%tail)
    if (integration_last_index/=7.or.any(abs(radial_workspace_a+4)>0)) error stop "quadrature workspace changed"
    call report_eta(1,6,7,cutoff,trial-saved,m)

    ! Equality keeps the last P, even if it extends past the saved support.
    trial(7,1) = cutoff
    trial(2:3,2) = [1.0_real64,2.0_real64]
    call measure_eta(saved,trial,6,cutoff,m)
    if (.not.m%valid.or.m%last_cut/=7) error stop "cutoff equality"
    call check(m%tail**2,1024.0_real64/720*sum(trial(7,:)**2))
    call check(m%full**2,m%interior**2+m%tail**2)
    call check(m%cut,m%full)

    trial = saved
    trial(6,:) = 0
    call measure_eta(saved(:6,:),trial(:6,:),6,cutoff,m)
    if (.not.m%valid.or.m%last_cut/=5.or.any(m%peak_outside/=0)) error stop "shorter trial"
    call check(m%interior**2,0.5_real64)
    call check(m%tail,0.0_real64)
    call check(m%cut,m%interior)
    call measure_eta(saved,saved,6,cutoff,m)
    if (.not.m%valid.or.m%full>0.or.m%cut>0) error stop "zero distance"
    trial = 0
    call measure_eta(saved,trial,6,cutoff,m)
    if (m%valid) error stop "empty cut"
    trial(3,1) = ieee_value(1.0_real64,ieee_quiet_nan)
    call measure_eta(saved,trial,6,cutoff,m)
    if (m%valid) error stop "nonfinite trial"
contains
    subroutine check(actual,expected)
        real(real64), intent(in) :: actual,expected
        if (.not.(abs(actual-expected)<=64*epsilon(actual)*max(abs(expected),tiny(actual)))) &
            error stop "incorrect quadrature or eta"
    end subroutine check
end program eta_decomposition
