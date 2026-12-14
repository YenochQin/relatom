! Compute the one-electron radial Dirac matrix element for two orbitals with the same kappa.
module one_electron_radial_integral
    implicit none (type, external)

    ! Module interface
    private
    public :: integrate_one_electron_radial
contains
    real(real64) function integrate_one_electron_radial (bra_orbital, ket_orbital, potential_mode)
        ! Module dependencies
        use debug_output_settings, only: angular_debug_unit, ensure_debug_output
        use, intrinsic :: iso_fortran_env, only: real64, error_unit
        use debug_output_settings, only: rmcdhf_debug_flags
        use atomic_calculation_state,           only: speed_of_light_au
        use radial_grid_state, only: radial_grid_derivative, radial_derivative_over_radius, transformed_grid_step
        use nuclear_potential_state,          only: negative_radius_times_potential
        use orbital_csf_basis, only: orbital_kappa, orbital_principal_n, orbital_symmetry_labels
        use radial_quadrature_workspace, only: radial_workspace_a, radial_workspace_b, integration_last_index
        use radial_wavefunctions, only: orbitals => current_radial_orbitals
        use radial_wavefunction_derivatives, only: differentiate_radial_wavefunctions
        use radial_quadrature, only: integrate_radial_grid
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: bra_orbital
        integer, intent(in) :: ket_orbital
        integer, intent(in) :: potential_mode

        ! Local declarations
        integer :: radial_index
        real(real64) :: derivative_term, small_component_mass_term, kappa_term, nuclear_potential_term
        if (orbital_kappa(bra_orbital) /= orbital_kappa(ket_orbital)) then
            write (error_unit, '("integrate_one_electron_radial: Attempt to calculate I(",1i2,1a2,",",1i2,1a2,")")') &
                orbital_principal_n(bra_orbital), orbital_symmetry_labels(bra_orbital), &
                & orbital_principal_n(ket_orbital), orbital_symmetry_labels(ket_orbital)
            stop
        end if
        integration_last_index = max(orbitals%last_grid_index(bra_orbital),orbitals%last_grid_index(ket_orbital))
        ! Differentiation stores h*dP/dt in workspace A and h*dQ/dt in workspace B.
        ! Overwrite A in place with the derivative integrand, then reuse it for the remaining radial integrands.
        call differentiate_radial_wavefunctions (ket_orbital)
        radial_workspace_a(1) = 0.0_real64
        do radial_index = 2, integration_last_index
            radial_workspace_a(radial_index) = orbitals%small_components(radial_index, &
                & bra_orbital)*radial_workspace_a(radial_index) - orbitals%large_components(radial_index, &
                & bra_orbital)*radial_workspace_b(radial_index)
        end do
        call integrate_radial_grid (derivative_term)
        derivative_term = speed_of_light_au*derivative_term/transformed_grid_step
        radial_workspace_a(1) = 0.0_real64
        do radial_index = 2, integration_last_index
            radial_workspace_a(radial_index) = &
                & radial_grid_derivative(radial_index)*orbitals%small_components(radial_index, &
                & bra_orbital)*orbitals%small_components(radial_index,ket_orbital)
        end do
        call integrate_radial_grid (small_component_mass_term)
        small_component_mass_term = -2.0_real64*speed_of_light_au*speed_of_light_au*small_component_mass_term
        radial_workspace_a(1) = 0.0_real64
        do radial_index = 2, integration_last_index
            radial_workspace_a(radial_index) = &
                & radial_derivative_over_radius(radial_index)*(orbitals%large_components(radial_index, &
                & bra_orbital)*orbitals%small_components(radial_index,ket_orbital) + &
                & orbitals%small_components(radial_index,bra_orbital)*orbitals%large_components(radial_index,ket_orbital))
        end do
        call integrate_radial_grid (kappa_term)
        kappa_term = kappa_term*speed_of_light_au*real(orbital_kappa(ket_orbital), kind=real64)
        ! Only mode zero includes the nuclear potential.
        if (potential_mode == 0) then
            radial_workspace_a(1) = 0.0_real64
            do radial_index = 2, integration_last_index
                radial_workspace_a(radial_index) = &
                    & radial_derivative_over_radius(radial_index)*negative_radius_times_potential(radial_index)* &
                    & (orbitals%large_components(radial_index,bra_orbital)* &
                    & orbitals%large_components(radial_index,ket_orbital) + orbitals%small_components(radial_index, &
                    & bra_orbital)*orbitals%small_components(radial_index,ket_orbital))
            end do
            call integrate_radial_grid (nuclear_potential_term)
            nuclear_potential_term = -nuclear_potential_term
        else
            nuclear_potential_term = 0.0_real64
        end if
        integrate_one_electron_radial = derivative_term + small_component_mass_term + kappa_term + nuclear_potential_term
        if (potential_mode==0 .and. rmcdhf_debug_flags(4)) then
            call ensure_debug_output()
            write (angular_debug_unit, '(/," I (",1i2,1a2,",",1i2,1a2,") = ",es20.12e3,/)') &
                orbital_principal_n(bra_orbital), &
                & orbital_symmetry_labels(bra_orbital), &
                & orbital_principal_n(ket_orbital), orbital_symmetry_labels(ket_orbital), &
                integrate_one_electron_radial
        end if
        if (potential_mode/=0 .and. rmcdhf_debug_flags(5)) then
            call ensure_debug_output()
            write (angular_debug_unit, '(/," K (",1i2,1a2,",",1i2,1a2,") = ",es20.12e3,/)') &
                orbital_principal_n(bra_orbital), &
                & orbital_symmetry_labels(bra_orbital), &
                & orbital_principal_n(ket_orbital), orbital_symmetry_labels(ket_orbital), &
                integrate_one_electron_radial
        end if
        return
        return
    end function integrate_one_electron_radial
end module one_electron_radial_integral
