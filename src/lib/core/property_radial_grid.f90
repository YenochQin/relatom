! Physical options and radial-grid initialization used by atomic property calculations.
module property_radial_grid
    use input_error_handling, only: flush_answer_prompt
    implicit none (type, external)
    private
    public :: initialize_property_radial_grid
contains
    ! The caller loads the nuclear model before choosing the property grid.
    subroutine initialize_property_radial_grid
        use, intrinsic :: iso_fortran_env, only: input_unit, output_unit, real64, error_unit
        use grasp_parameters, only: max_radial_points
        use hamiltonian_correction_flags, only: use_first_order_csf_perturbation
        use atomic_calculation_state, only: working_tolerance, nuclear_charge, speed_of_light_au, vacuum_speed_of_light_au
        use calculation_input_defaults, only: nondefault_options_flag
        use first_order_csf_cutoffs, only: first_order_csf_cutoff
        use radial_grid_state, only: radial_point_count, radial_grid_scale, transformed_grid_step, asymptotic_grid_step
        use nuclear_model_parameters_state, only: nuclear_model_parameter_count
        use yes_no_input, only: read_yes_no
        use radial_stencil_weights, only: initialize_radial_stencil_weights
        use radial_grid_setup, only: initialize_radial_grid, write_radial_grid_parameters
        implicit none (type, external)

        logical :: revise_light_speed
        logical :: enable_first_order_perturbation, revise_grid_parameters

        if (nondefault_options_flag /= 0) then
            write (output_unit, *) "The physical speed of light in"
            write (output_unit, '(1x,a,1x,es0.16e3,a)') " atomic units is", vacuum_speed_of_light_au, ";"
            revise_light_speed = read_yes_no("revise this value? (y/n)")
            if (revise_light_speed) then
                write (output_unit, *) "Enter speed_of_light_au in atomic units:"
                call flush_answer_prompt()
                read (input_unit, *) speed_of_light_au
                write (error_unit, "(a)") ""
            else
                speed_of_light_au = vacuum_speed_of_light_au
            end if
        else
            speed_of_light_au = vacuum_speed_of_light_au
        end if
        if (nondefault_options_flag /= 0) then
            write (output_unit, *) "Treat contributions of some configuration state functions"
            enable_first_order_perturbation = read_yes_no("as first-order perturbations? (y/n)")
            if (enable_first_order_perturbation) then
                use_first_order_csf_perturbation = .true.
                write (output_unit, *) "Enter first_order_csf_cutoff, the number of configuration state functions"
                write (output_unit, *) "to treat variationally. Higher indices are treated by perturbation theory."
                call flush_answer_prompt()
                read (input_unit, *) first_order_csf_cutoff
                write (error_unit, "(a)") ""
            else
                use_first_order_csf_perturbation = .false.
                first_order_csf_cutoff = 0
            end if
        else
            use_first_order_csf_perturbation = .false.
            first_order_csf_cutoff = 0
        end if
        ! The point-nucleus default uses up to 220 points. Finite nuclei use the full grid capacity.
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
            write (output_unit, *) "The default radial grid parameters"
            write (output_unit, *) " for this case are:"
            call write_radial_grid_parameters(output_unit)
            revise_grid_parameters = read_yes_no("revise these values? (y/n)")
            if (revise_grid_parameters) then
                write (output_unit, *) "Enter radial_grid_scale (Bohr radii):"
                call flush_answer_prompt()
                read (input_unit, *) radial_grid_scale
                write (error_unit, "(a)") ""
                write (output_unit, *) "Enter transformed_grid_step (dimensionless):"
                call flush_answer_prompt()
                read (input_unit, *) transformed_grid_step
                write (error_unit, "(a)") ""
                write (output_unit, *) "Enter asymptotic_grid_step (Bohr radii, zero for an exponential grid):"
                call flush_answer_prompt()
                read (input_unit, *) asymptotic_grid_step
                write (error_unit, "(a)") ""
                write (output_unit, *) "Enter radial_point_count (number of grid points):"
                call flush_answer_prompt()
                read (input_unit, *) radial_point_count
                write (error_unit, "(a)") ""
            end if
        end if
        ! Derive the working tolerance from the final transformed-grid step.
        working_tolerance = transformed_grid_step**6
        call initialize_radial_stencil_weights
        call initialize_radial_grid
    end subroutine initialize_property_radial_grid
end module property_radial_grid
