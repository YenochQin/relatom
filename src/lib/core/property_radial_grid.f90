! Physical options and radial-grid initialization used by atomic property calculations.
module property_radial_grid
    use application_config, only: cfg_has, cfg_int, cfg_real
    use radial_config, only: apply_grid
    implicit none (type, external)
    private
    public :: initialize_property_radial_grid
contains
    ! The caller loads the nuclear model before choosing the property grid.
    subroutine initialize_property_radial_grid
        use iso_fortran_env, only: real64
        use grasp_parameters, only: max_radial_points
        use relativistic_parameters, only: initialize_relativity
        use atomic_calculation_state, only: working_tolerance, nuclear_charge
        use physical_constants, only: vacuum_speed_of_light_au
        use first_order_csf_cutoffs, only: first_order_csf_cutoff, use_first_order_csf_perturbation
        use radial_grid_state, only: radial_point_count, radial_grid_scale, transformed_grid_step, asymptotic_grid_step
        use nuclear_model_parameters_state, only: nuclear_model_parameter_count
        use radial_stencil_weights, only: initialize_radial_stencil_weights
        use radial_operations, only: initialize_radial_grid
        implicit none (type, external)

        call initialize_relativity(cfg_real("speed_of_light_au",vacuum_speed_of_light_au))
        use_first_order_csf_perturbation = cfg_has("first_order_csf_cutoff")
        first_order_csf_cutoff = cfg_int("first_order_csf_cutoff")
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
        call apply_grid()
        ! Derive the working tolerance from the final transformed-grid step.
        working_tolerance = transformed_grid_step**6
        call initialize_radial_stencil_weights
        call initialize_radial_grid
    end subroutine initialize_property_radial_grid
end module property_radial_grid
