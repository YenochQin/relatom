! Build the fourth-order vacuum-polarization contribution on the radial grid.
module build_fourth_order_vacuum_polarization_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: build_fourth_order_vacuum_polarization
contains

    ! Use Fullerton and Rinker, Phys. Rev. A 13, 1283–1287 (1976), Eqs. (11) and (12).
    ! Add the fourth-order term to the second-order potential in radial_workspace_b.
    subroutine build_fourth_order_vacuum_polarization
        ! Module dependencies
        use debug_output_settings, only: angular_debug_unit, ensure_debug_output
        use, intrinsic :: iso_fortran_env, only: real64
        use grasp_parameters,   only: max_radial_points
        use debug_output_settings, only: rmcdhf_debug_flags
        use atomic_calculation_state, only: max_radial_points, nuclear_charge, pi, machine_precision, vacuum_speed_of_light_au
        use radial_grid_state, only: radial_grid, radial_point_count
        use nuclear_model_parameters_state, only: nuclear_model_parameter_count
        use nuclear_charge_distribution, only: zdist
        use radial_quadrature_workspace, only: integration_last_index, radial_workspace_a, radial_workspace_b

        ! Procedure interfaces
        use fullerton_rinker_l_function_interface, only: fullerton_rinker_l_function

        ! Module dependencies
        use radial_quadrature, only: integrate_radial_grid
        implicit none (type, external)

        ! Local declarations
        integer :: source_grid_index
        real(real64) :: finite_nucleus_prefactor, finite_nucleus_potential_value
        integer :: point_nucleus_grid_index, target_grid_index, half_grid_point_count, row_count, printed_row_index, &
            first_grid_index, second_grid_index
        real(real64) :: fourth_order_potential(max_radial_points)
        real(real64) :: epsi, twocv, point_nucleus_prefactor, point_nucleus_radius, point_kernel_argument, &
            point_nucleus_potential_value, target_radius, scaled_target_radius, scaled_source_radius, &
            kernel_radius_difference, kernel_radius_sum
        ! Overall initialization
        epsi = machine_precision*machine_precision
        twocv = vacuum_speed_of_light_au + vacuum_speed_of_light_au
        ! Potential for point nucleus: equation (12)
        point_nucleus_prefactor = -nuclear_charge/(pi*vacuum_speed_of_light_au)**2
        fourth_order_potential(1) = 0.0_real64
        point_nucleus_grid_index = 1
        do
            point_nucleus_grid_index = point_nucleus_grid_index + 1
            point_nucleus_radius = radial_grid(point_nucleus_grid_index)
            point_kernel_argument = twocv*point_nucleus_radius
            point_nucleus_potential_value = (point_nucleus_prefactor/point_nucleus_radius)*fullerton_rinker_l_function &
                (point_kernel_argument,1)
            if (abs(point_nucleus_potential_value) >= epsi) then
                fourth_order_potential(point_nucleus_grid_index) = point_nucleus_potential_value
                if (point_nucleus_grid_index >= radial_point_count) exit
            else
                fourth_order_potential(point_nucleus_grid_index:radial_point_count) = 0.0_real64
                exit
            end if
        end do
        ! Potential for finite nucleus: equation (11)
        if (nuclear_model_parameter_count == 2) then
            finite_nucleus_prefactor = -1.0_real64/(pi*vacuum_speed_of_light_au**3)
            fourth_order_potential(1) = 0.0_real64
            target_grid_index = 1
            do
                target_grid_index = target_grid_index + 1
                target_radius = radial_grid(target_grid_index)
                scaled_target_radius = twocv*target_radius
                radial_workspace_a(1) = 0.0_real64
                do source_grid_index = 2, integration_last_index
                    scaled_source_radius = twocv*radial_grid(source_grid_index)
                    kernel_radius_difference = abs(scaled_target_radius - scaled_source_radius)
                    kernel_radius_sum = scaled_target_radius + scaled_source_radius
                    radial_workspace_a(source_grid_index) = (fullerton_rinker_l_function(kernel_radius_difference, &
                        0) - fullerton_rinker_l_function(kernel_radius_sum,0))*zdist(source_grid_index)
                end do
                call integrate_radial_grid (finite_nucleus_potential_value)
                finite_nucleus_potential_value = finite_nucleus_potential_value*finite_nucleus_prefactor/target_radius
                ! Get out of the loop if the asymptotic region has been reached
                if (abs(finite_nucleus_potential_value) >= epsi) then
                    if (abs((fourth_order_potential(target_grid_index)-finite_nucleus_potential_value)/ &
                        finite_nucleus_potential_value) > 1.0e-3_real64) then
                        fourth_order_potential(target_grid_index) = finite_nucleus_potential_value
                        if (target_grid_index < radial_point_count) cycle
                    end if
                end if
                exit
            end do
        end if
        if (rmcdhf_debug_flags(8)) then
            call ensure_debug_output()
            write (angular_debug_unit, '(/,/,/," ++++++++++ VAC4 ++++++++++"/,/,2(" -------- r -------- ----- VV2 (r) -----",&
                &" ----- VV4 (r) -----"))')
            half_grid_point_count = radial_point_count/2
            if (2*half_grid_point_count == radial_point_count) then
                row_count = half_grid_point_count
            else
                row_count = half_grid_point_count + 1
            end if
            do printed_row_index = 1, row_count
                first_grid_index = printed_row_index
                second_grid_index = first_grid_index + row_count
                if (second_grid_index <= radial_point_count) then
                    call ensure_debug_output()
                    write (angular_debug_unit, '(6(1x,1es20.12e3))') radial_grid(first_grid_index), &
                        radial_workspace_b(first_grid_index), fourth_order_potential(first_grid_index), &
                        radial_grid(second_grid_index), radial_workspace_b( &
                        & second_grid_index), fourth_order_potential(&
                        second_grid_index)
                else if (first_grid_index <= radial_point_count) then
                    call ensure_debug_output()
                    write (angular_debug_unit, '(6(1x,1es20.12e3))') radial_grid(first_grid_index), &
                        radial_workspace_b(first_grid_index), fourth_order_potential(first_grid_index)
                end if
            end do
        end if
        ! Generate total vacuum-polarization potential
        radial_workspace_b(:radial_point_count) = fourth_order_potential(:radial_point_count) + radial_workspace_b &
            (:radial_point_count)
        return
        return
    end subroutine build_fourth_order_vacuum_polarization
end module build_fourth_order_vacuum_polarization_interface
