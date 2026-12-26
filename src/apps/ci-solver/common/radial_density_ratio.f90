! Compare the near-nucleus density of an orbital with its hydrogenic reference for self-energy scaling.
module radial_density_ratio_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: radial_density_ratio
contains

    ! Integrate each spinor's P**2 + Q**2 over the same inner region and return the ratio.
    real(real64) function radial_density_ratio (large_component_values, small_component_values, last_radial_index, &
        & principal_n, kappa, &
        & effective_nuclear_charge)
        !  Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use grasp_parameters,   only: max_radial_points
        use radial_grid_state, only: radial_grid_derivative
        use hydrogenic_radial_components, only: hydrogenic_large_component, hydrogenic_small_component
        use radial_quadrature_workspace, only: integration_last_index, radial_workspace_a
        use dirac_coulomb_radial_orbital, only: evaluate_dirac_coulomb_orbital
        use radial_quadrature, only: integrate_radial_grid
        implicit none (type, external)

        ! Arguments
        integer , intent(in) :: last_radial_index
        integer  :: principal_n
        integer  :: kappa
        real(real64)  :: effective_nuclear_charge
        real(real64), intent(in) :: large_component_values(max_radial_points)
        real(real64), intent(in) :: small_component_values(max_radial_points)

        ! Local declarations
        integer :: hydrogenic_last_grid_index, radial_index
        real(real64) :: hydrogenic_energy, hydrogenic_origin_parameter, calculated_density_integral, hydrogenic_density_integral
        ! Set up the hydrogenic orbital
        call evaluate_dirac_coulomb_orbital (principal_n, kappa, effective_nuclear_charge, hydrogenic_energy, &
            hydrogenic_origin_parameter, &
            hydrogenic_large_component, hydrogenic_small_component, hydrogenic_last_grid_index)
        ! Limit integration to the last common sample satisfying the radial-grid derivative cutoff.
        integration_last_index = 0
        do radial_index = 2, min(hydrogenic_last_grid_index,last_radial_index)
            if (radial_grid_derivative(radial_index) > 0.0219_real64) cycle
            integration_last_index = radial_index
        end do
        if (integration_last_index == 0) error stop "radial_density_ratio: no radial point within the density cutoff"
        radial_workspace_a(1) = 0.0_real64
        radial_workspace_a(2:integration_last_index) = &
            (large_component_values(2:integration_last_index)*large_component_values(2:integration_last_index)+ &
            small_component_values(2:integration_last_index)* &
            & small_component_values(2:integration_last_index))*radial_grid_derivative(2:integration_last_index)
        call integrate_radial_grid (calculated_density_integral)
        radial_workspace_a(2:integration_last_index) = (hydrogenic_large_component(2:integration_last_index)* &
            hydrogenic_large_component(2:integration_last_index)+ &
            hydrogenic_small_component(2:integration_last_index)*hydrogenic_small_component(2:integration_last_index))* &
                radial_grid_derivative(2:integration_last_index)
        call integrate_radial_grid (hydrogenic_density_integral)
        if (.not. (hydrogenic_density_integral > 0.0_real64)) error stop &
            "radial_density_ratio: no positive reference density integral"
        radial_density_ratio = calculated_density_integral/hydrogenic_density_integral
        return
    end function radial_density_ratio
end module radial_density_ratio_interface
