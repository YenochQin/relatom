! Read nuclear and grid settings and initialize the radial grid and nuclear potential.
module read_calculation_options_interface
    use application_config, only: cfg_real
    use radial_config, only: apply_grid
    implicit none (type, external)

    ! Module interface
    private
    public :: read_calculation_options
contains

    subroutine read_calculation_options
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use nucleus_data_format, only: nucleus_data_filename
        use relativistic_parameters, only: initialize_relativity
        use atomic_calculation_state, only: working_tolerance, nuclear_charge
        use physical_constants, only: vacuum_speed_of_light_au
        use grasp_parameters, only: max_radial_points
        use radial_grid_state, only: radial_grid_scale, transformed_grid_step, asymptotic_grid_step, radial_point_count
        use nuclear_model_parameters_state, only: nuclear_model_parameter_count
        use nucleus_data_input, only: read_nucleus_data
        use radial_stencil_weights, only: initialize_radial_stencil_weights
        use radial_operations, only: initialize_radial_grid
        use radial_operations, only: calculate_nuclear_coulomb_potential
        implicit none (type, external)

        ! Local declarations

        call read_nucleus_data (nucleus_data_filename)
        ! The point-nucleus default uses up to 220 points. The finite-nucleus default uses the full radial grid capacity.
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
        call apply_grid()
        call initialize_relativity(cfg_real("speed_of_light_au",vacuum_speed_of_light_au))
        ! Compute the working tolerance from the final transformed grid step, including any user change.
        working_tolerance = transformed_grid_step**6
        call initialize_radial_stencil_weights
        call initialize_radial_grid
        call calculate_nuclear_coulomb_potential
        return
    end subroutine read_calculation_options
end module read_calculation_options_interface
