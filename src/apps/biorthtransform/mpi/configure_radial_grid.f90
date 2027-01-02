! Set default radial-grid parameters and apply the available input overrides.
module configure_radial_grid_interface
    use application_config, only: cfg_real
    use radial_config, only: apply_grid
    implicit none (type, external)

    ! Module interface
    private
    public :: configure_radial_grid
contains

    subroutine configure_radial_grid
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use grasp_parameters,   only: max_radial_points
        use relativistic_parameters, only: initialize_relativity
        use mpi_relativity, only: verify_relativity
        use atomic_calculation_state, only: nuclear_charge, working_tolerance
        use physical_constants, only: vacuum_speed_of_light_au
        use radial_grid_state, only: radial_point_count, radial_grid_scale, transformed_grid_step, asymptotic_grid_step
        use nuclear_model_parameters_state, only: nuclear_model_parameter_count
        implicit none (type, external)

        ! Local declarations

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
        ! Estimate the working tolerance from the radial grid step.
        working_tolerance = transformed_grid_step**6

        call initialize_relativity(cfg_real("speed_of_light_au",vacuum_speed_of_light_au))
        call verify_relativity()

        return
    end subroutine configure_radial_grid
end module configure_radial_grid_interface
