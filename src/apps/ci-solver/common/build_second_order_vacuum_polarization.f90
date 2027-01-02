! Build the second-order vacuum-polarization contribution on the radial grid.
module build_second_order_vacuum_polarization_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: build_second_order_vacuum_polarization
contains

    ! Use Fullerton and Rinker, Phys. Rev. A 13, 1283–1287 (1976), Eqs. (1) and (4).
    ! Return the tabulated potential in radial_workspace_b.
    subroutine build_second_order_vacuum_polarization
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use atomic_calculation_state, only: nuclear_charge, machine_precision
        use qed_scaling, only: twice_vacuum_speed
        use physical_constants, only: vacuum_speed_of_light_au
        use mathematical_constants, only: pi
        use radial_grid_state, only: radial_point_count, radial_grid
        use nuclear_model_parameters_state, only: nuclear_model_parameter_count
        use nuclear_charge_distribution, only: zdist
        use radial_quadrature_workspace, only: integration_last_index, radial_workspace_a, radial_workspace_b

        ! Procedure interfaces
        use fullerton_rinker_k, only: fullerton_rinker_k_function

        ! Module dependencies
        use radial_quadrature, only: integrate_radial_grid
        implicit none (type, external)

        ! Local declarations
        integer :: source_grid_index
        real(real64) :: finite_nucleus_prefactor, finite_nucleus_potential_value
        integer :: point_nucleus_grid_index, target_grid_index
        real(real64) :: epsi, point_nucleus_prefactor, point_nucleus_radius, point_kernel_argument, &
            point_nucleus_potential_value, target_radius, scaled_target_radius, scaled_source_radius, &
            kernel_radius_difference, kernel_radius_sum
        ! Overall initialization
        epsi = machine_precision*machine_precision
        ! Potential for a point nucleus: equation (1)
        ! This is also the asymptotic form for a finite nucleus.
        point_nucleus_prefactor = -(2.0_real64*nuclear_charge)/(3.0_real64*pi*vacuum_speed_of_light_au)
        radial_workspace_b(1) = 0.0_real64
        point_nucleus_grid_index = 1
        do
            point_nucleus_grid_index = point_nucleus_grid_index + 1
            point_nucleus_radius = radial_grid(point_nucleus_grid_index)
            point_kernel_argument = twice_vacuum_speed*point_nucleus_radius
            point_nucleus_potential_value = (point_nucleus_prefactor/point_nucleus_radius)*fullerton_rinker_k_function &
                (point_kernel_argument,1)
            if (abs(point_nucleus_potential_value) >= epsi) then
                radial_workspace_b(point_nucleus_grid_index) = point_nucleus_potential_value
                if (point_nucleus_grid_index >= radial_point_count) exit
            else
                radial_workspace_b(point_nucleus_grid_index:radial_point_count) = 0.0_real64
                exit
            end if
        end do
        ! Potential for a finite nucleus: equation (4)
        if (nuclear_model_parameter_count == 2) then
            finite_nucleus_prefactor = -2.0_real64/(3.0_real64*vacuum_speed_of_light_au**2)
            ! Set up integrand
            radial_workspace_b(1) = 0.0_real64
            target_grid_index = 1
            do
                target_grid_index = target_grid_index + 1
                target_radius = radial_grid(target_grid_index)
                scaled_target_radius = twice_vacuum_speed*target_radius
                radial_workspace_a(1) = 0.0_real64
                do source_grid_index = 2, integration_last_index
                    scaled_source_radius = twice_vacuum_speed*radial_grid(source_grid_index)
                    kernel_radius_difference = abs(scaled_target_radius - scaled_source_radius)
                    kernel_radius_sum = scaled_target_radius + scaled_source_radius
                    radial_workspace_a(source_grid_index) = (fullerton_rinker_k_function(kernel_radius_difference, &
                        0) - fullerton_rinker_k_function(kernel_radius_sum,0))*zdist(source_grid_index)
                end do
                call integrate_radial_grid (finite_nucleus_potential_value)
                finite_nucleus_potential_value = finite_nucleus_potential_value*finite_nucleus_prefactor/target_radius
                ! Get out of loop if the asymptotic value has been attained
                if (abs(finite_nucleus_potential_value) >= epsi) then
                    if (abs((finite_nucleus_potential_value - radial_workspace_b(target_grid_index))/ &
                        finite_nucleus_potential_value) > 1.0e-5_real64) then
                        radial_workspace_b(target_grid_index) = finite_nucleus_potential_value
                        if (target_grid_index < radial_point_count) cycle
                    end if
                end if
                exit
            end do
        end if
        return
    end subroutine build_second_order_vacuum_polarization
end module build_second_order_vacuum_polarization_interface
