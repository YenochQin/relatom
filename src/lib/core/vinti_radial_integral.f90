! Evaluate a Vinti radial integral for the specific mass-shift operator.
module vinti_radial_integral_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: vinti_radial_integral
contains

    ! Use the larger final grid index of the two orbitals for both parts of the integral.
    real(real64) function vinti_radial_integral (first_orbital, second_orbital)
        ! Module dependencies
        use debug_output_settings, only: angular_debug_unit, ensure_debug_output
        use, intrinsic :: iso_fortran_env, only: real64
        use debug_output_settings, only: rmcdhf_debug_flags
        use radial_grid_state, only: radial_derivative_over_radius, transformed_grid_step
        use orbital_csf_basis, only: orbital_kappa, orbital_principal_n, orbital_symmetry_labels
        use radial_quadrature_workspace, only: integration_last_index, radial_workspace_a, radial_workspace_b
        use radial_wavefunctions, only: orbitals => current_radial_orbitals
        use radial_wavefunction_derivatives, only: differentiate_radial_wavefunctions
        use radial_quadrature, only: integrate_radial_grid
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: first_orbital
        integer, intent(in) :: second_orbital

        ! Local declarations
        integer :: radial_index, first_orbital_kappa, second_orbital_kappa, large_component_kappa_difference, &
            small_component_kappa_difference
        real(real64) :: derivative_integral, large_component_correction_weight, small_component_correction_weight, &
            inverse_radius_correction

        integration_last_index = max(orbitals%last_grid_index(first_orbital),orbitals%last_grid_index(second_orbital))
        ! Differentiate the second orbital and remove the grid-step factor after quadrature.
        call differentiate_radial_wavefunctions (second_orbital)
        radial_workspace_a(1) = 0.0_real64
        do radial_index = 2, integration_last_index
            radial_workspace_a(radial_index) = orbitals%large_components(radial_index,first_orbital)*radial_workspace_a &
                (radial_index) + &
                orbitals%small_components(radial_index,first_orbital)*radial_workspace_b(radial_index)
        end do
        call integrate_radial_grid (derivative_integral)
        derivative_integral = derivative_integral/transformed_grid_step
        ! Form the 1/r correction from the two kappa values and subtract it from the derivative term.
        first_orbital_kappa = orbital_kappa(first_orbital)
        second_orbital_kappa = orbital_kappa(second_orbital)
        large_component_kappa_difference = first_orbital_kappa*(first_orbital_kappa + 1) - second_orbital_kappa* &
            (second_orbital_kappa + 1)
        large_component_correction_weight = 0.5_real64*real(large_component_kappa_difference, kind=real64)
        small_component_kappa_difference = (-first_orbital_kappa*((-first_orbital_kappa) + 1)) + second_orbital_kappa* &
            ((-second_orbital_kappa) + 1)
        small_component_correction_weight = 0.5_real64*real(small_component_kappa_difference, kind=real64)
        radial_workspace_a(1) = 0.0_real64
        do radial_index = 2, integration_last_index
            radial_workspace_a(radial_index) = radial_derivative_over_radius(radial_index)*(large_component_correction_weight* &
                orbitals%large_components(radial_index, &
                first_orbital)*orbitals%large_components(radial_index, &
                & second_orbital) + &
                & small_component_correction_weight*orbitals%small_components(radial_index,first_orbital)* &
                    orbitals%small_components(radial_index,second_orbital))
        end do
        call integrate_radial_grid (inverse_radius_correction)
        vinti_radial_integral = derivative_integral - inverse_radius_correction

        if (rmcdhf_debug_flags(6)) then
            call ensure_debug_output()
            write (angular_debug_unit, '(/,"vinti_radial_integral: V (",1i2,1a2,",",1i2,1a2,") = ",es20.12e3)') &
                orbital_principal_n(first_orbital), orbital_symmetry_labels(first_orbital), orbital_principal_n(second_orbital), &
                & orbital_symmetry_labels(second_orbital), vinti_radial_integral
        end if
        return
        return
    end function vinti_radial_integral
end module vinti_radial_integral_interface
