! Compute the radial part of a relativistic hyperfine matrix element.
module hyperfine_radial_integral_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: hyperfine_radial_integral
contains

    ! Integrate r**radial_power times the sum of the cross terms P_a Q_b and Q_a P_b.
    real(real64) function hyperfine_radial_integral (first_orbital_index, second_orbital_index, radial_power)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use radial_grid_state, only: radial_grid, radial_grid_derivative
        use radial_quadrature_workspace, only: integration_last_index, radial_workspace_a
        use radial_wavefunctions, only: orbitals => current_radial_orbitals
        use radial_quadrature, only: integrate_radial_grid
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: first_orbital_index
        integer, intent(in) :: second_orbital_index
        integer, intent(in) :: radial_power

        ! Local declarations
        integer :: radial_index
        real(real64) :: radial_integral_value
        ! Integrate only over the radial grid shared by both orbitals.
        integration_last_index = min(orbitals%last_grid_index(first_orbital_index),orbitals%last_grid_index(second_orbital_index))
        ! The quadrature skips the origin.
        radial_workspace_a(1) = 0.0_real64
        do radial_index = 2, integration_last_index
            radial_workspace_a(radial_index) = radial_grid(radial_index)**radial_power*(orbitals%large_components(radial_index, &
                & first_orbital_index)*orbitals%small_components(radial_index, &
                second_orbital_index) + &
                & orbitals%small_components(radial_index,first_orbital_index)*orbitals%large_components(radial_index, &
                    & second_orbital_index))* &
                & radial_grid_derivative(radial_index)
        end do
        ! Perform integration
        call integrate_radial_grid (radial_integral_value)
        hyperfine_radial_integral = radial_integral_value
        return
    end function hyperfine_radial_integral
end module hyperfine_radial_integral_interface
