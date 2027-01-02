! Adjust the trial energy to match the radial solutions at the designated grid point.
module orbital_binding
    implicit none (type, external)

    ! Module interface
    private
    public :: binding_terms,total_binding
contains

    ! Estimate the trial orbital energy from the exchange, direct and kinetic radial integrals.
    subroutine binding_terms(orbital_index,terms)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use relativistic_parameters, only: relativity
        use radial_grid_state, only: radial_grid_derivative, radial_derivative_over_radius, transformed_grid_step
        use orbital_csf_basis, only: orbital_kappa
        use scf_radial_potentials, only: large_exchange_source, small_exchange_source
        use radial_potential, only: orbital_y_potential
        use radial_quadrature_workspace, only: integration_last_index, radial_workspace_a, radial_workspace_b
        use radial_wavefunctions, only: orbitals => current_radial_orbitals
        use radial_quadrature, only: integrate_radial_grid
        use radial_wavefunction_derivatives, only: differentiate_radial_wavefunctions
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: orbital_index
        real(real64), intent(out) :: terms(5)

        ! Local declarations
        integer :: radial_index
        real(real64) :: piece1, piece2, piece3, piece4, piece5
        ! Initialization
        integration_last_index = orbitals%last_grid_index(orbital_index)
        ! Exchange term
        radial_workspace_a(1) = 0.0_real64
        do radial_index = 2, integration_last_index
            radial_workspace_a(radial_index) = (orbitals%large_components(radial_index,orbital_index)*small_exchange_source &
                (radial_index)-orbitals%small_components(radial_index, &
                & orbital_index)*large_exchange_source(radial_index))*radial_derivative_over_radius(radial_index)
        end do
        call integrate_radial_grid (piece1)
        piece1 = relativity%speed_of_light_au*piece1
        ! Direct term
        radial_workspace_a(1) = 0.0_real64
        do radial_index = 2, integration_last_index
            radial_workspace_a(radial_index) = (orbitals%large_components(radial_index,orbital_index)**2 + &
                orbitals%small_components(radial_index, &
                & orbital_index)**2)*orbital_y_potential(radial_index)*radial_derivative_over_radius(radial_index)
        end do
        call integrate_radial_grid (piece2)
        ! Kinetic energy terms
        radial_workspace_a(1) = 0.0_real64
        do radial_index = 2, integration_last_index
            radial_workspace_a(radial_index) = orbitals%small_components(radial_index,orbital_index)**2*radial_grid_derivative &
                (radial_index)
        end do
        call integrate_radial_grid (piece3)
        piece3 = relativity%twice_speed_of_light_squared()*piece3
        radial_workspace_a(1) = 0.0_real64
        do radial_index = 2, integration_last_index
            radial_workspace_a(radial_index) = (orbitals%large_components(radial_index,orbital_index)*orbitals%small_components &
                (radial_index, &
                & orbital_index))*radial_derivative_over_radius(radial_index)
        end do
        call integrate_radial_grid (piece4)
        piece4 = -2.0_real64*real(orbital_kappa(orbital_index), kind=real64)*relativity%speed_of_light_au*piece4
        call differentiate_radial_wavefunctions (orbital_index)
        radial_workspace_a(1) = 0.0_real64
        do radial_index = 2, integration_last_index
            radial_workspace_a(radial_index) = orbitals%large_components(radial_index,orbital_index)*radial_workspace_b &
                (radial_index) - &
                orbitals%small_components(radial_index,orbital_index)*radial_workspace_a(radial_index)
        end do
        call integrate_radial_grid (piece5)
        piece5 = relativity%speed_of_light_au*piece5/transformed_grid_step
        terms = [piece1,piece2,piece3,piece4,piece5]
    end subroutine

    pure real(real64) function total_binding(terms)
        use iso_fortran_env, only: real64
        real(real64), intent(in) :: terms(5)
        total_binding = terms(1)+terms(2)+terms(3)+terms(4)+terms(5)
    end function
end module orbital_binding
