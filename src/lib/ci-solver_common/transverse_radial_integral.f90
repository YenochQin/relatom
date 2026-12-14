! Compute the radial contribution of the transverse interaction for an orbital quartet.
module transverse_radial_integral_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: transverse_radial_integral
contains

    ! This routine evaluates transverse interaction integrals:
    !
    !                        (k)
    !                       S   (a,c;b,d;w)
    !
    ! where w = wac if IW = 1, and w= wbd if IW = 2.
    real(real64) function transverse_radial_integral (ac_radial_product, orbital_a, orbital_c, bd_radial_product, orbital_b, &
        & orbital_d, multipole_rank, kernel_frequency_slot)
        ! Module dependencies
        use debug_output_settings, only: angular_debug_unit, ensure_debug_output
        use, intrinsic :: iso_fortran_env, only: real64
        use grasp_parameters,   only: max_radial_points
        use bessel_function_workspace, only: breit_phi_minus_one, breit_psi_minus_one, &
            max_radial_points, breit_photon_wave_numbers
        use debug_output_settings, only: rmcdhf_debug_flags
        use radial_grid_state, only: radial_grid, radial_grid_derivative, radial_derivative_over_radius
        use orbital_csf_basis, only: orbital_principal_n, orbital_symmetry_labels
        use radial_quadrature_workspace, only: integration_last_index, radial_workspace_a, radial_workspace_b
        use radial_wavefunctions, only: current_radial_orbitals

        ! Procedure interfaces
        use evaluate_breit_hartree_z_interface, only: evaluate_breit_hartree_z

        ! Module dependencies
        use radial_quadrature, only: integrate_radial_grid
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: orbital_a, orbital_b, orbital_c, orbital_d
        integer, intent(in) :: multipole_rank, kernel_frequency_slot
        real(real64), intent(in) :: ac_radial_product(max_radial_points)
        real(real64), intent(in) :: bd_radial_product(max_radial_points)

        ! Local declarations
        integer :: ac_last_grid_index, bd_last_grid_index
        real(real64) :: tkeep(max_radial_points)
        real(real64) :: epsi, photon_wave_number, two_rank_plus_one_real, radial_integral_value

        epsi = 1.0e-10_real64
        photon_wave_number = breit_photon_wave_numbers(kernel_frequency_slot)
        two_rank_plus_one_real = real(multipole_rank + multipole_rank + 1, kind=real64)
        ac_last_grid_index = min(current_radial_orbitals%last_grid_index(orbital_a), &
            & current_radial_orbitals%last_grid_index(orbital_c))
        bd_last_grid_index = min(current_radial_orbitals%last_grid_index(orbital_b), &
            & current_radial_orbitals%last_grid_index(orbital_d))
        !          (k-1)
        ! Compute Z     (rho  ; s)
        !                   ac
        radial_workspace_a(:ac_last_grid_index) = ac_radial_product(:ac_last_grid_index)
        integration_last_index = ac_last_grid_index
        call evaluate_breit_hartree_z (multipole_rank - 1, orbital_a, orbital_c)
        if (abs(photon_wave_number) < epsi) then
            ! W = 0 case
            tkeep(:integration_last_index) = radial_workspace_b(:integration_last_index)
            call evaluate_breit_hartree_z (multipole_rank + 1, orbital_a, orbital_c)
            integration_last_index = min(integration_last_index,bd_last_grid_index)
            radial_workspace_a(1) = 0.0_real64
            radial_workspace_a(2:integration_last_index) = &
                bd_radial_product(2:integration_last_index)*radial_derivative_over_radius(2:integration_last_index)* &
                    (radial_workspace_b(2:integration_last_index)-tkeep(2:integration_last_index))
            call integrate_radial_grid (radial_integral_value)
            transverse_radial_integral = two_rank_plus_one_real*radial_integral_value*0.5_real64
        else
            ! Finite w: see I P Grant and B J McKenzie, J Phys B: At Mol Phys,
            ! 13 (1980) 2671-2681
            tkeep(:integration_last_index) = radial_workspace_b(:integration_last_index)
            radial_workspace_a(:integration_last_index) = -radial_workspace_a(:integration_last_index)* &
                breit_phi_minus_one(1,kernel_frequency_slot, &
                :integration_last_index)
            call evaluate_breit_hartree_z (multipole_rank - 1, orbital_a, orbital_c)
            integration_last_index = min(integration_last_index,bd_last_grid_index)
            radial_workspace_a(1) = 0.0_real64
            radial_workspace_a(2:integration_last_index) = ((1.0_real64 + breit_psi_minus_one(2,kernel_frequency_slot, &
                2:integration_last_index))*radial_workspace_b(2:integration_last_index)-tkeep(2:integration_last_index)* &
                    breit_psi_minus_one&
                (2,kernel_frequency_slot, &
                    2:integration_last_index))*bd_radial_product(2:integration_last_index)/radial_grid(2: &
                        & integration_last_index)**2* &
                        radial_derivative_over_radius(2:integration_last_index)
            call integrate_radial_grid (radial_integral_value)
            transverse_radial_integral = (two_rank_plus_one_real/photon_wave_number)**2*radial_integral_value
            radial_workspace_a(:bd_last_grid_index) = bd_radial_product(:bd_last_grid_index)*(1.0_real64 + &
                & breit_phi_minus_one(2,kernel_frequency_slot,:bd_last_grid_index))
            integration_last_index = bd_last_grid_index
            call evaluate_breit_hartree_z (multipole_rank + 1, orbital_b, orbital_d)
            integration_last_index = min(integration_last_index,ac_last_grid_index)
            radial_workspace_a(1) = 0.0_real64
            radial_workspace_a(2:integration_last_index) = ac_radial_product(2:integration_last_index)*(1.0_real64 + &
                breit_psi_minus_one(1,kernel_frequency_slot, &
                2:integration_last_index))*radial_workspace_b(2:integration_last_index)*radial_grid(2:integration_last_index)&
                *radial_grid_derivative(2:integration_last_index)
            call integrate_radial_grid (radial_integral_value)
            transverse_radial_integral = transverse_radial_integral - radial_integral_value*photon_wave_number* &
                photon_wave_number/real((2*multipole_rank + 3)*(2*multipole_rank - 1), kind=real64)
        end if
        if (rmcdhf_debug_flags(11)) then
            call ensure_debug_output()
            write (angular_debug_unit, '("  (",1i2,")"/,"S     (",1i2,1a2,",",1i2,1a2,"|",1i2,1a2,",",1i2,1a2,";",1i2,&
                &") = ",es20.12e3)') multipole_rank, orbital_principal_n(orbital_a), orbital_symmetry_labels(orbital_a), &
                & orbital_principal_n(orbital_c), &
                & orbital_symmetry_labels(orbital_c), orbital_principal_n(orbital_b)&
                , orbital_symmetry_labels(orbital_b), orbital_principal_n(orbital_d), orbital_symmetry_labels(orbital_d), &
                    kernel_frequency_slot, radial_integral_value
        end if
        return
        return
    end function transverse_radial_integral
end module transverse_radial_integral_interface
