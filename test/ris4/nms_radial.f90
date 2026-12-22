! Manufactured finite-nucleus spinors. Test the actual NMS routine without a CSF or SCF calculation.
program nms_radial
    use iso_fortran_env, only: dp => real64
    use ieee_arithmetic, only: ieee_is_finite
    use atomic_calculation_state, only: nuclear_charge, speed_of_light_au
    use debug_output_settings, only: rmcdhf_debug_flags
    use grasp_parameters, only: max_radial_points
    use orbital_csf_basis, only: orbital_kappa
    use radial_grid_state, only: radial_grid, radial_grid_scale, radial_point_count, transformed_grid_step, &
        asymptotic_grid_step, radial_grid_derivative
    use radial_grid_setup, only: initialize_radial_grid
    use radial_stencil_weights, only: initialize_radial_stencil_weights
    use radial_wavefunctions, only: allocate_radial_orbital_set, orbitals => current_radial_orbitals
    use normal_mass_shift_radial_integral_interface, only: normal_mass_shift_radial_integral
    use radial_wavefunction_derivatives, only: differentiate_radial_wavefunctions
    use radial_quadrature_workspace, only: radial_workspace_a, integration_last_index
    use radial_quadrature, only: integrate_radial_grid
    implicit none (type, external)

    real(dp), parameter :: scales(*) = [1.e-4_dp, 1.e-5_dp], steps(*) = [0.05_dp, 0.025_dp]
    real(dp), parameter :: alpha(*) = [1.0_dp, 1.5_dp, 1.5_dp], amplitude(*) = [0.25_dp, 0.125_dp, -0.25_dp]
    integer :: status, i, j, kappa, ket, m, t, k
    real(dp) :: leading, total, expected(2), exact, max_error(4), measured(4), coarse(4)

    call allocate_radial_orbital_set(orbitals,3,status)
    if (status /= 0) error stop "NMS fixture allocation"
    rmcdhf_debug_flags = .false.
    nuclear_charge = 32.0_dp
    speed_of_light_au = 137.035999139_dp
    asymptotic_grid_step = 0.0_dp
    do i = 1,size(scales)
        radial_grid_scale = scales(i)
        do j = 1,size(steps)
            transformed_grid_step = steps(j)
            ! At r >= 8 the Gaussian product is below exp(-128).
            radial_point_count = 1+ceiling(log(1+8/radial_grid_scale)/transformed_grid_step)
            if (radial_point_count > max_radial_points) error stop "NMS fixture grid too short"
            call initialize_radial_stencil_weights
            call initialize_radial_grid
            orbitals%last_grid_index = radial_point_count
            max_error = 0
            do kappa = -2,2
                if (kappa == 0) cycle
                orbital_kappa(:3) = kappa
                m = abs(kappa)+merge(1,0,kappa>0)
                t = 2*abs(kappa)+1-m
                ! P = r^m exp(-alpha r^2), Q = amplitude r^t exp(-alpha r^2).
                do k = 1,3
                    associate(r=>radial_grid(:radial_point_count))
                        orbitals%large_components(:radial_point_count,k) = r**m*exp(-alpha(k)*r**2)
                        orbitals%small_components(:radial_point_count,k) = amplitude(k)*r**t*exp(-alpha(k)*r**2)
                    end associate
                end do
                ! Diagonal, ordinary off-diagonal, and cancellation of the leading recoil power.
                do ket = 1,3
                    call normal_mass_shift_radial_integral(1,ket,total,leading)
                    expected = reference(m,t,kappa,ket)
                    measured(:2) = [leading,total]
                    call recoil(m,t,ket,measured(3),measured(4),exact)
                    if (.not.all(ieee_is_finite(measured))) error stop "nonfinite NMS integral"
                    max_error = max(max_error,abs(measured-[expected,exact,exact]))
                end do
            end do
            print '(6es16.7)',radial_grid_scale, transformed_grid_step, max_error
            if (j == 1) then
                coarse = max_error
            else
                ! Use the core quadrature fixture's absolute accuracy on this fine grid.
                if (any(max_error > 1.e-12_dp)) error stop "NMS fine-grid Gaussian integral"
                if (any(max_error > coarse)) error stop "NMS error increased on grid refinement"
            end if
        end do
    end do
contains
    ! Integral of r^power exp(-beta r^2) over the positive half-line.
    pure real(dp) function moment(power,beta)
        integer, intent(in) :: power
        real(dp), intent(in) :: beta
        real(dp) :: s
        s = 0.5_dp*(power+1)
        moment = gamma(s)/(2*beta**s)
    end function

    pure function reference(u,v,kap,b) result(values)
        integer, intent(in) :: u,v,kap,b
        real(dp) :: values(2), beta, kinetic, recoil, factor, scale
        integer :: l, component
        beta = alpha(1)+alpha(b)
        kinetic = 0
        do component = 1,2
            l = merge(u,v,component==1)
            factor = merge(1.0_dp,amplitude(1)*amplitude(b),component==1)
            kinetic = kinetic+factor*((l*l+l*(l-1))*moment(2*l-2,beta)-2*l*beta*moment(2*l,beta) &
                +4*alpha(1)*alpha(b)*moment(2*l+2,beta))
        end do
        scale = amplitude(1)+amplitude(b)
        recoil = (2*u+kap-1)*scale*moment(u+v-2,beta) &
            -4*(amplitude(1)*alpha(b)+amplitude(b)*alpha(1))*moment(u+v,beta)
        values = 0.5_dp*[kinetic, kinetic-nuclear_charge/speed_of_light_au*recoil]
    end function

    ! Replace only P' in the third integral to separate quadrature error from differencing.
    subroutine recoil(u,v,b,numerical,area,answer)
        integer, intent(in) :: u,v,b
        real(dp), intent(out) :: numerical,area,answer
        real(dp) :: beta, first, second, da(max_radial_points)
        beta = alpha(1)+alpha(b)
        first = u*(amplitude(1)+amplitude(b))
        second = 2*(amplitude(1)*alpha(b)+amplitude(b)*alpha(1))
        answer = first*moment(u+v-2,beta)-second*moment(u+v,beta)
        integration_last_index = radial_point_count
        call differentiate_radial_wavefunctions(1)
        da(:radial_point_count) = radial_workspace_a(:radial_point_count)
        call differentiate_radial_wavefunctions(b)
        associate(n=>radial_point_count,q=>orbitals%small_components)
            radial_workspace_a(1) = 0
            radial_workspace_a(2:n) = (q(2:n,1)*radial_workspace_a(2:n)+q(2:n,b)*da(2:n))/radial_grid(2:n)
        end associate
        call integrate_radial_grid(numerical)
        numerical = numerical/transformed_grid_step
        associate(r=>radial_grid(:radial_point_count))
            radial_workspace_a(:radial_point_count) = r**(u+v-2)*(first-second*r**2)*exp(-beta*r**2) &
                *radial_grid_derivative(:radial_point_count)
        end associate
        call integrate_radial_grid(area)
    end subroutine
end program
