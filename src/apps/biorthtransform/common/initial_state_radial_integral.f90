module initial_state_radial_integral_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: initial_state_radial_integral
contains

    ! Integrate r**k * (P_i*P_j + Q_i*Q_j) over the two initial-state orbitals' common radial support.
    real(real64) function initial_state_radial_integral (first_orbital, second_orbital, radius_power)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use radial_grid_state, only: radial_grid, radial_grid_derivative
        use radial_quadrature_workspace, only: integration_last_index, radial_workspace_a
        use radial_wavefunctions, only: initial_radial_orbitals
        use radial_quadrature, only: integrate_radial_grid
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: first_orbital
        integer, intent(in) :: second_orbital
        integer, intent(in) :: radius_power

        ! Local declarations
        integer :: radial_index
        real(real64) :: radial_integral
        ! Limit the integral to the supported radial grid points.
        integration_last_index = min(initial_radial_orbitals%last_grid_index(first_orbital), &
            initial_radial_orbitals%last_grid_index(second_orbital))
        ! Include the radial grid Jacobian and set the integrand at the origin to zero.
        radial_workspace_a(1) = 0.0_real64
        do radial_index = 2, integration_last_index
            radial_workspace_a(radial_index) = radial_grid(radial_index)**radius_power* &
                (initial_radial_orbitals%large_components(radial_index,first_orbital)* &
                    initial_radial_orbitals%large_components(radial_index,second_orbital) + &
                initial_radial_orbitals%small_components(radial_index,first_orbital)* &
                    initial_radial_orbitals%small_components(radial_index,second_orbital))*radial_grid_derivative(radial_index)
        end do
        call integrate_radial_grid (radial_integral)
        initial_state_radial_integral = radial_integral
        return
    end function initial_state_radial_integral
end module initial_state_radial_integral_interface
