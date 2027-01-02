! Apply explicit overrides after each application's nuclear-model defaults.
module radial_config
    use application_config, only: cfg_flag, cfg_int, cfg_real, record_config
    implicit none (type, external)
    private
    public :: apply_grid, record_radial_config
contains
    ! Use the final grid when the non-default radial options are visible.
    subroutine record_radial_config()
        use relativistic_parameters, only: relativity
        use radial_grid_state, only: radial_grid_scale, transformed_grid_step, asymptotic_grid_step, radial_point_count

        if (cfg_flag("default_settings",.true.)) return
        call record_config("speed_of_light_au",relativity%speed_of_light_au)
        call record_config("grid.radial_grid_scale",radial_grid_scale)
        call record_config("grid.transformed_grid_step",transformed_grid_step)
        call record_config("grid.asymptotic_grid_step",asymptotic_grid_step)
        call record_config("grid.radial_point_count",radial_point_count)
    end subroutine

    subroutine apply_grid()
        use radial_grid_state, only: radial_grid_scale, transformed_grid_step, asymptotic_grid_step, radial_point_count
        radial_grid_scale = cfg_real("grid.radial_grid_scale",radial_grid_scale)
        transformed_grid_step = cfg_real("grid.transformed_grid_step",transformed_grid_step)
        asymptotic_grid_step = cfg_real("grid.asymptotic_grid_step",asymptotic_grid_step)
        radial_point_count = cfg_int("grid.radial_point_count",radial_point_count)
    end subroutine

end module radial_config
