! Evaluate the second radial factor for the relativistic specific mass shift.
module specific_mass_shift_radial_integral_2_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: specific_mass_shift_radial_integral_2
contains

    real(real64) function specific_mass_shift_radial_integral_2 (bra_orbital_index, ket_orbital_index)
        !  Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use radial_grid_state, only: radial_grid, radial_grid_derivative
        use radial_quadrature_workspace, only: integration_last_index, radial_workspace_a
        use radial_wavefunctions, only: orbitals => current_radial_orbitals
        use atomic_calculation_state, only: nuclear_charge, speed_of_light_au

        ! Procedure interfaces
        use first_spin_angular_factor_interface, only: first_spin_angular_factor
        use second_spin_angular_factor_interface, only: second_spin_angular_factor

        ! Module dependencies
        use radial_quadrature, only: integrate_radial_grid
        implicit none (type, external)

        ! Arguments
        integer ,intent(in)  :: bra_orbital_index, ket_orbital_index

        ! Local declarations
        integer      :: radial_index
        real(real64) :: mixed_component_integral, bra_small_spin_factor, ket_small_spin_factor
        ! Integrate only over the radial grid shared by both orbitals.
        integration_last_index = min (orbitals%last_grid_index(bra_orbital_index),orbitals%last_grid_index(ket_orbital_index))
        call first_spin_angular_factor(2,bra_orbital_index,ket_orbital_index,bra_small_spin_factor)
        call second_spin_angular_factor(2,bra_orbital_index,ket_orbital_index,ket_small_spin_factor)
        radial_workspace_a(1) = 0.0_real64
        do radial_index = 2,integration_last_index
            radial_workspace_a(radial_index) = &
                & radial_grid_derivative(radial_index)*(bra_small_spin_factor*orbitals%small_components(radial_index, &
                bra_orbital_index)*orbitals%large_components(radial_index, &
                & ket_orbital_index) &
                -         ket_small_spin_factor*orbitals%large_components(radial_index, &
                    & bra_orbital_index)*orbitals%small_components(radial_index,ket_orbital_index))/radial_grid(radial_index)
        end do
        ! Perform integration
        call integrate_radial_grid (mixed_component_integral)
        specific_mass_shift_radial_integral_2 = -mixed_component_integral*nuclear_charge/speed_of_light_au
        return
    end function specific_mass_shift_radial_integral_2
end module specific_mass_shift_radial_integral_2_interface
