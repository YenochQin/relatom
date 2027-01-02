! Compute the one-electron radial integral for the relativistic normal mass shift.
module normal_mass_shift_radial_integral_interface
    use isotope_radial_factors, only: mass_denominators, prepare_mass_denominators
    implicit none (type, external)

    ! Module interface
    private
    public :: normal_mass_shift_radial_integral
    interface normal_mass_shift_radial_integral
        module procedure single_nms_integral, tabulated_nms_integral
    end interface
contains
    subroutine single_nms_integral(bra_orbital_index,ket_orbital_index,total_nms_integral,leading_nms_integral)
        use iso_fortran_env, only: real64
        use radial_wavefunctions, only: orbitals => current_radial_orbitals
        integer, intent(in) :: bra_orbital_index, ket_orbital_index
        real(real64), intent(out) :: total_nms_integral, leading_nms_integral
        type(mass_denominators) :: mass

        call prepare_mass_denominators(mass,max(orbitals%last_grid_index(bra_orbital_index), &
            orbitals%last_grid_index(ket_orbital_index)))
        call tabulated_nms_integral(bra_orbital_index,ket_orbital_index,total_nms_integral,leading_nms_integral,mass)
    end subroutine

    subroutine tabulated_nms_integral(bra_orbital_index,ket_orbital_index,total_nms_integral,leading_nms_integral,mass)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: error_unit
        use, intrinsic :: iso_fortran_env, only: real64
        use grasp_parameters,    only: radial_workspace_capacity
        use relativistic_parameters, only: relativity
        use atomic_calculation_state, only: nuclear_charge
        use radial_grid_state, only: radial_workspace_capacity, radial_grid, radial_grid_derivative
        use radial_wavefunctions, only: orbitals => current_radial_orbitals
        use orbital_csf_basis, only: orbital_kappa, orbital_principal_n, orbital_symmetry_labels
        use radial_quadrature_workspace, only: integration_last_index, radial_workspace_capacity, radial_workspace_a, &
            radial_workspace_b
        use radial_wavefunction_derivatives, only: differentiate_radial_wavefunctions
        use radial_quadrature, only: integrate_radial_grid
        implicit none (type, external)

        ! Arguments
        type(mass_denominators), intent(in) :: mass
        real(real64), intent(out) :: total_nms_integral, leading_nms_integral
        integer, intent(in) :: bra_orbital_index
        integer, intent(in) :: ket_orbital_index

        ! Local declarations
        real(real64) :: bra_large_derivative(radial_workspace_capacity), ket_large_derivative(radial_workspace_capacity), &
            & bra_small_derivative(radial_workspace_capacity), &
            ket_small_derivative(radial_workspace_capacity)
        real(real64) :: large_l_factor, small_l_factor, derivative_kinetic_term, angular_kinetic_term, &
            & derivative_recoil_term, angular_recoil_term
        integer :: bra_kappa, ket_kappa, radial_index, bra_large_l, ket_large_l, unused_bra_two_j, ket_two_j, ket_small_l
        leading_nms_integral   = 0.0_real64
        total_nms_integral = 0.0_real64
        bra_kappa = orbital_kappa(bra_orbital_index)
        ket_kappa = orbital_kappa(ket_orbital_index)
        ! The orbital pair contributes only when both kappa values match.
        if (bra_kappa /= ket_kappa) then
            write (error_unit,'("normal_mass_shift_radial_integral: Attempt to calculate I(",1i2,1a2,",",1i2,1a2,")")') &
                orbital_principal_n(bra_orbital_index),orbital_symmetry_labels(bra_orbital_index), &
                    & orbital_principal_n(ket_orbital_index), &
                & orbital_symmetry_labels(ket_orbital_index)
            stop
        end if
        ! Determine the l quantum numbers
        if (bra_kappa > 0) then
            bra_large_l =  bra_kappa
        else
            bra_large_l = -bra_kappa-1
        end if
        if (ket_kappa > 0) then
            ket_large_l =  ket_kappa
        else
            ket_large_l = -ket_kappa-1
        end if
        if (bra_large_l /= ket_large_l) return
        ! Determine j and the orbital angular momentum of the small component.
        unused_bra_two_j = 2*iabs(orbital_kappa(bra_orbital_index))-1
        ket_two_j = 2*iabs(orbital_kappa(ket_orbital_index))-1
        ket_small_l = ket_two_j - ket_large_l
        integration_last_index = max (orbitals%last_grid_index(bra_orbital_index),orbitals%last_grid_index(ket_orbital_index))
        ! Kinetic energy contribution
        !
        ! Piece involving derivatives
        call differentiate_radial_wavefunctions (bra_orbital_index)
        bra_large_derivative(1) = 0.0_real64
        bra_small_derivative(1) = 0.0_real64
        do radial_index = 2,integration_last_index
            bra_large_derivative(radial_index) = radial_workspace_a(radial_index)
            bra_small_derivative(radial_index) = radial_workspace_b(radial_index)
        end do
        call differentiate_radial_wavefunctions (ket_orbital_index)
        ket_large_derivative(1) = 0.0_real64
        ket_small_derivative(1) = 0.0_real64
        do radial_index = 2,integration_last_index
            ket_large_derivative(radial_index) = radial_workspace_a(radial_index)
            ket_small_derivative(radial_index) = radial_workspace_b(radial_index)
        end do
        radial_workspace_a(1) = 0.0_real64
        do radial_index = 2,integration_last_index
            radial_workspace_a(radial_index) = &
                & (bra_large_derivative(radial_index)*ket_large_derivative(radial_index)+bra_small_derivative(radial_index)* &
                & ket_small_derivative(radial_index))/radial_grid_derivative(radial_index)
        end do
        call integrate_radial_grid (derivative_kinetic_term)
        derivative_kinetic_term = derivative_kinetic_term/mass%step_squared
        large_l_factor = real(ket_large_l*(ket_large_l+1), kind=real64)
        small_l_factor = real(ket_small_l*(ket_small_l+1), kind=real64)
        radial_workspace_a(1) = 0.0_real64
        do radial_index = 2,integration_last_index
            radial_workspace_a(radial_index) = radial_grid_derivative(radial_index) &
                *(large_l_factor*orbitals%large_components(radial_index,bra_orbital_index)*orbitals%large_components(radial_index, &
                & ket_orbital_index)+small_l_factor*orbitals%small_components(radial_index,bra_orbital_index)* &
                & orbitals%small_components(radial_index,ket_orbital_index)) &
                /mass%radius_squared(radial_index)
        end do
        call integrate_radial_grid (angular_kinetic_term)
        ! Pieces not involving derivatives
        radial_workspace_a(1) = 0.0_real64
        do radial_index = 2,integration_last_index
            radial_workspace_a(radial_index) = (orbitals%small_components(radial_index, &
                & bra_orbital_index)*ket_large_derivative(radial_index)+orbitals%small_components(radial_index, &
                ket_orbital_index)*bra_large_derivative(radial_index))/radial_grid(radial_index)
        end do
        call integrate_radial_grid (derivative_recoil_term)
        derivative_recoil_term = -2.0_real64*nuclear_charge*derivative_recoil_term/mass%light_step
        if (ket_kappa /= 1) then
            radial_workspace_a(1) = 0.0_real64
            do radial_index = 2,integration_last_index
                radial_workspace_a(radial_index) = radial_grid_derivative(radial_index) &
                    * (orbitals%small_components(radial_index,bra_orbital_index)*orbitals%large_components(radial_index, &
                    & ket_orbital_index)+orbitals%large_components(radial_index,bra_orbital_index)* &
                    & orbitals%small_components(radial_index,ket_orbital_index)) &
                    /mass%radius_squared(radial_index)
            end do
            call integrate_radial_grid (angular_recoil_term)
            angular_recoil_term = -angular_recoil_term*nuclear_charge*(real(ket_kappa, kind=real64)-1.0_real64)/ &
                relativity%speed_of_light_au
        else
            angular_recoil_term = 0.0_real64
        end if
        leading_nms_integral = 0.5_real64*(derivative_kinetic_term+angular_kinetic_term)
        total_nms_integral = 0.5_real64*(derivative_kinetic_term+angular_kinetic_term+derivative_recoil_term+angular_recoil_term)
    end subroutine tabulated_nms_integral
end module normal_mass_shift_radial_integral_interface
