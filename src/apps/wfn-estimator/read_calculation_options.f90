! Read nuclear and grid settings and initialize the radial grid and nuclear potential.
module read_calculation_options_interface
    use input_error_handling, only: flush_answer_prompt
    implicit none (type, external)

    ! Module interface
    private
    public :: read_calculation_options
contains

    subroutine read_calculation_options
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: input_unit, output_unit
        use, intrinsic :: iso_fortran_env, only: real64
        use nucleus_data_format, only: nucleus_data_filename
        use atomic_calculation_state, only: working_tolerance, nuclear_charge, speed_of_light_au, vacuum_speed_of_light_au
        use grasp_parameters, only: max_radial_points
        use calculation_input_defaults, only: nondefault_options_flag
        use radial_grid_state, only: radial_grid_scale, transformed_grid_step, asymptotic_grid_step, radial_point_count
        use nuclear_model_parameters_state, only: nuclear_model_parameter_count
        use yes_no_input, only: read_yes_no
        use nucleus_data_input, only: read_nucleus_data
        use radial_stencil_weights, only: initialize_radial_stencil_weights
        use radial_grid_setup, only: initialize_radial_grid, write_radial_grid_parameters
        use nuclear_coulomb_potential, only: calculate_nuclear_coulomb_potential
        implicit none (type, external)

        ! Local declarations
        logical :: revise_setting

        call read_nucleus_data (nucleus_data_filename)
        ! The point-nucleus default uses up to 220 points. The finite-nucleus default uses the full radial grid capacity.
        speed_of_light_au = vacuum_speed_of_light_au
        if (nuclear_model_parameter_count == 0) then
            radial_grid_scale = exp((-65.0_real64/16.0_real64))/nuclear_charge
            transformed_grid_step = 0.5_real64**4
            radial_point_count = min(220,max_radial_points)
        else
            radial_grid_scale = 2.0e-6_real64/nuclear_charge
            transformed_grid_step = 5.0e-2_real64
            radial_point_count = max_radial_points
        end if
        asymptotic_grid_step = 0.0_real64
        if (nondefault_options_flag /= 0) then
            write (output_unit, *) "Change the default speed of light ", &
                "or radial grid parameters?"
            revise_setting = read_yes_no()
            if (revise_setting) then
                write (output_unit, '(1x,2a,es24.16e3,a)') "The physical speed of light in ", &
                    "atomic units is", vacuum_speed_of_light_au, ";"
                revise_setting = read_yes_no("revise this value? (y/n)")
                if (revise_setting) then
                    write (output_unit, *) "Enter speed_of_light_au in atomic units:"
                    call flush_answer_prompt()
                    read (input_unit, *) speed_of_light_au
                    write (output_unit, "(a)") ""
                end if
                write (output_unit, *) "The default radial grid parameters ", &
                    "for this case are:"
                call write_radial_grid_parameters(output_unit)
                revise_setting = read_yes_no("revise these values? (y/n)")
                if (revise_setting) then
                    write (output_unit, *) "Enter radial_grid_scale (Bohr radii):"
                    call flush_answer_prompt()
                    read (input_unit, *) radial_grid_scale
                    write (output_unit, "(a)") ""
                    write (output_unit, *) "Enter transformed_grid_step (dimensionless):"
                    call flush_answer_prompt()
                    read (input_unit, *) transformed_grid_step
                    write (output_unit, "(a)") ""
                    write (output_unit, *) "Enter asymptotic_grid_step (Bohr radii, zero for an exponential grid):"
                    call flush_answer_prompt()
                    read (input_unit, *) asymptotic_grid_step
                    write (output_unit, "(a)") ""
                    write (output_unit, *) "Enter radial_point_count (number of grid points):"
                    call flush_answer_prompt()
                    read (input_unit, *) radial_point_count
                    write (output_unit, "(a)") ""
                end if
            end if
        end if
        ! Compute the working tolerance from the final transformed grid step, including any user change.
        working_tolerance = transformed_grid_step**6
        call initialize_radial_stencil_weights
        call initialize_radial_grid
        call calculate_nuclear_coulomb_potential
        return
    end subroutine read_calculation_options
end module read_calculation_options_interface
