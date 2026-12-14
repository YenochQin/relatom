! Construct the transformed radial grid and its Jacobian, including the workspace padding.
module radial_grid_setup
    implicit none (type, external)

    ! Module interface
    private
    public :: initialize_radial_grid, write_radial_grid_parameters, write_radial_grid_summary
contains
    subroutine initialize_radial_grid
        use hartree_yz_functions, only: invalidate_hartree_powers
        ! Module dependencies
        use debug_output_settings, only: angular_debug_unit, ensure_debug_output
        use, intrinsic :: iso_fortran_env, only: real64
        use debug_output_settings, only: rmcdhf_debug_flags
        use atomic_calculation_state, only: machine_precision
        use radial_grid_state, only: radial_point_count, radial_grid, radial_grid_derivative, radial_derivative_over_radius, &
            radial_grid_scale, transformed_grid_step, asymptotic_grid_step
        implicit none (type, external)

        ! Local declarations
        integer :: grid_points_with_padding, radial_index, half_grid_point_count, debug_row_count, debug_row_index, &
            & left_grid_index, right_grid_index
        real(real64) :: exp_grid_step, exp_grid_coordinate, exp_grid_coordinate_minus_one, newton_relative_tolerance, &
            & grid_step_ratio, previous_radius_estimate, radius_estimate, transformed_coordinate, shifted_radius_estimate, &
            & grid_equation_residual, &
            inverse_grid_equation_derivative, radius_correction
        call invalidate_hartree_powers()
        ! Add ten workspace samples beyond the active grid.
        grid_points_with_padding = radial_point_count + 10
        radial_grid(1) = 0.0_real64
        radial_derivative_over_radius(1) = 0.0_real64
        ! Use the exponential transform when the asymptotic step is zero. Otherwise solve the mixed grid equation.
        if (asymptotic_grid_step == 0.0_real64) then
            radial_grid_derivative(1) = radial_grid_scale
            exp_grid_step = exp(transformed_grid_step)
            exp_grid_coordinate = 1.0_real64
            do radial_index = 2, grid_points_with_padding
                exp_grid_coordinate = exp_grid_step*exp_grid_coordinate
                exp_grid_coordinate_minus_one = exp_grid_coordinate - 1.0_real64
                radial_grid(radial_index) = radial_grid_scale*exp_grid_coordinate_minus_one
                radial_grid_derivative(radial_index) = radial_grid_scale*exp_grid_coordinate
                radial_derivative_over_radius(radial_index) = exp_grid_coordinate/exp_grid_coordinate_minus_one
            end do
        else
            ! Solve t = log(1+r/r0) + (h/hp)*r. The inverse slope is the stored dr/dt.
            newton_relative_tolerance = 1.0e3_real64*machine_precision
            grid_step_ratio = transformed_grid_step/asymptotic_grid_step
            radial_grid_derivative(1) = radial_grid_scale/(grid_step_ratio*radial_grid_scale + 1.0_real64)
            previous_radius_estimate = 0.0_real64
            radius_estimate = 0.0_real64
            do radial_index = 2, grid_points_with_padding
                transformed_coordinate = transformed_grid_step*real(radial_index - 1, kind=real64)
                do
                    shifted_radius_estimate = radius_estimate + radial_grid_scale
                    grid_equation_residual = log(shifted_radius_estimate/radial_grid_scale) + grid_step_ratio*radius_estimate &
                        & - transformed_coordinate
                    inverse_grid_equation_derivative = shifted_radius_estimate / &
                        (grid_step_ratio*shifted_radius_estimate + 1.0_real64)
                    radius_correction = -grid_equation_residual*inverse_grid_equation_derivative
                    radius_estimate = previous_radius_estimate + radius_correction
                    if (abs(radius_correction/radius_estimate) < newton_relative_tolerance) exit
                    previous_radius_estimate = radius_estimate
                end do
                radial_grid(radial_index) = radius_estimate
                shifted_radius_estimate = radius_estimate + radial_grid_scale
                inverse_grid_equation_derivative = shifted_radius_estimate/(grid_step_ratio*shifted_radius_estimate + 1.0_real64)
                radial_grid_derivative(radial_index) = inverse_grid_equation_derivative
                radial_derivative_over_radius(radial_index) = inverse_grid_equation_derivative/radius_estimate
            end do
        end if
        if (rmcdhf_debug_flags(1)) then
            call ensure_debug_output()
            write (angular_debug_unit, '(/,A)') "Radial grid and derivatives with respect to the transformed coordinate"
            write (angular_debug_unit, '(2(1X,A19,1X,A22,1X,A29))') &
                "radial_grid", "radial_grid_derivative", "radial_derivative_over_radius", &
                "radial_grid", "radial_grid_derivative", "radial_derivative_over_radius"
            half_grid_point_count = radial_point_count/2
            if (2*half_grid_point_count == radial_point_count) then
                debug_row_count = half_grid_point_count
            else
                debug_row_count = half_grid_point_count + 1
            end if
            do debug_row_index = 1, debug_row_count
                left_grid_index = debug_row_index
                right_grid_index = left_grid_index + debug_row_count
                if (right_grid_index <= radial_point_count) then
                    call ensure_debug_output()
                    write (angular_debug_unit, '(2(1x,es20.12e3,1x,es22.12e3,1x,es29.12e3))') &
                        radial_grid(left_grid_index), radial_grid_derivative(left_grid_index), &
                        & radial_derivative_over_radius(left_grid_index), radial_grid(right_grid_index), &
                        & radial_grid_derivative(right_grid_index), &
                        radial_derivative_over_radius(right_grid_index)
                else if (left_grid_index <= radial_point_count) then
                    call ensure_debug_output()
                    write (angular_debug_unit, '(2(1x,es20.12e3,1x,es22.12e3,1x,es29.12e3))') &
                        radial_grid(left_grid_index), radial_grid_derivative(left_grid_index), &
                        & radial_derivative_over_radius(left_grid_index)
                end if
            end do
        end if
        return
        return
    end subroutine initialize_radial_grid

    subroutine write_radial_grid_parameters(report_unit)
        use, intrinsic :: iso_fortran_env, only: output_unit
        use radial_grid_state, only: radial_grid_scale, transformed_grid_step, asymptotic_grid_step, radial_point_count
        integer, intent(in) :: report_unit

        if (report_unit == output_unit) then
            write (report_unit, "(2x,a,t25,a,es20.12e3,a)") "radial_grid_scale", "= ", radial_grid_scale, " Bohr radii", &
                "transformed_grid_step", "= ", transformed_grid_step, " (dimensionless)", &
                "asymptotic_grid_step", "= ", asymptotic_grid_step, " Bohr radii"
            write (report_unit, "(2x,a,t25,a,i0)") "radial_point_count", "= ", radial_point_count
            return
        end if
        write (report_unit, '(A,ES20.12E3,A)') "  radial_grid_scale = ", radial_grid_scale, " Bohr radii"
        write (report_unit, '(A,ES20.12E3,A)') "  transformed_grid_step = ", transformed_grid_step, " (dimensionless)"
        write (report_unit, '(A,ES20.12E3,A)') "  asymptotic_grid_step = ", asymptotic_grid_step, " Bohr radii"
        write (report_unit, '(A,I0)') "  radial_point_count = ", radial_point_count
    end subroutine write_radial_grid_parameters

    subroutine write_radial_grid_summary(report_unit)
        use, intrinsic :: iso_fortran_env, only: real64
        use radial_grid_state, only: radial_grid, radial_point_count, asymptotic_grid_step
        integer, intent(in) :: report_unit

        write (report_unit, '(A)') "Radial grid: r = radial_grid(i), i = 1, ..., radial_point_count", &
            "  x = (i - 1) * transformed_grid_step"
        if (abs(asymptotic_grid_step) <= 0.0_real64) then
            write (report_unit, '(A)') "  r = radial_grid_scale * (exp(x) - 1)"
        else
            write (report_unit, '(A)') "  log(1 + r / radial_grid_scale) + r * transformed_grid_step / asymptotic_grid_step = x"
        end if
        call write_radial_grid_parameters(report_unit)
        write (report_unit, '(A,ES20.12E3,A)') "  radial_grid(1) = ", radial_grid(1), " Bohr radii", &
            "  radial_grid(2) = ", radial_grid(2), " Bohr radii", &
            "  radial_grid(radial_point_count) = ", radial_grid(radial_point_count), " Bohr radii"
    end subroutine write_radial_grid_summary
end module radial_grid_setup
