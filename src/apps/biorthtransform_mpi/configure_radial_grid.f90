! Set default radial-grid parameters and apply the available input overrides.
module configure_radial_grid_interface
    use input_error_handling, only: flush_answer_prompt
    implicit none (type, external)

    ! Module interface
    private
    public :: configure_radial_grid
contains

    subroutine configure_radial_grid
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: input_unit, output_unit, error_unit
        use, intrinsic :: iso_fortran_env, only: real64
        use grasp_parameters,   only: max_radial_points
        use atomic_calculation_state,           only: speed_of_light_au, vacuum_speed_of_light_au, nuclear_charge, working_tolerance
        use calculation_input_defaults, only: nondefault_options_flag
        use radial_grid_setup, only: write_radial_grid_parameters
        use radial_grid_state, only: radial_point_count, radial_grid_scale, transformed_grid_step, asymptotic_grid_step
        use nuclear_model_parameters_state, only: nuclear_model_parameter_count
        use mpi_state, only: mpi_bcast, mpi_comm_world, mpi_double_precision, mpi_error_code, mpi_integer, mpi_rank
        use yes_no_input, only: read_yes_no
        use mpi_io_errors, only: terminal_abort => abort_input_mpi
        implicit none (type, external)

        ! Local declarations
        logical   :: revise_speed_of_light
        logical :: revise_radial_grid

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
            if (mpi_rank == 0) then
                write (output_unit, *) "The default radial grid parameters"
                write (output_unit, *) " for this case are:"
                call write_radial_grid_parameters(output_unit)
                revise_radial_grid = read_yes_no("revise these values? (y/n)", abort_handler=terminal_abort)
                if (revise_radial_grid) then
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
            call mpi_bcast(radial_grid_scale,1,mpi_double_precision,0,mpi_comm_world,mpi_error_code)
            call mpi_bcast(transformed_grid_step,1,mpi_double_precision,0,mpi_comm_world,mpi_error_code)
            call mpi_bcast(asymptotic_grid_step,1,mpi_double_precision,0,mpi_comm_world,mpi_error_code)
            call mpi_bcast (radial_point_count, 1, mpi_integer, 0, mpi_comm_world, mpi_error_code)
        end if
        ! Estimate the working tolerance from the radial grid step.
        working_tolerance = transformed_grid_step**6

        if (nondefault_options_flag /= 0) then
            if(mpi_rank == 0) then
                write (output_unit, *) "The physical speed of light in"
                write (output_unit, '(1x,a,1x,es0.16e3,a)') " atomic units is", vacuum_speed_of_light_au, ";"
                revise_speed_of_light = read_yes_no("revise this value? (y/n)", abort_handler=terminal_abort)
                if (revise_speed_of_light) then
                    write (output_unit, *) "Enter speed_of_light_au in atomic units:"
                    call flush_answer_prompt()
                    read (input_unit, *) speed_of_light_au
                    write (error_unit, "(a)") ""
                else
                    speed_of_light_au = vacuum_speed_of_light_au
                end if
            end if
            call mpi_bcast(speed_of_light_au,1,mpi_double_precision,0,mpi_comm_world,mpi_error_code)
        else
            speed_of_light_au = vacuum_speed_of_light_au
        end if

        return
    end subroutine configure_radial_grid
end module configure_radial_grid_interface
