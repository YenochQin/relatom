! Read the multipole, radial-grid, and output options for the transition calculation.
module read_transition_options_interface
    use application_config, only: cfg_real
    use radial_config, only: apply_grid
    implicit none (type, external)

    ! Module interface
    private
    public :: read_transition_options
contains

    subroutine read_transition_options(nucleus_file_path, pair, report)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use relativistic_parameters, only: initialize_relativity
        use atomic_calculation_state, only: working_tolerance, nuclear_charge
        use physical_constants, only: vacuum_speed_of_light_au
        use grasp_parameters, only: max_radial_points
        use biorthogonal_state_files, only: biorthogonal_pair
        use run_report, only: terminal_report
        use transition_line_report, only: begin_transition_report
        use first_order_csf_cutoffs, only: first_order_csf_cutoff, use_first_order_csf_perturbation
        use radial_grid_state, only: transformed_grid_step, asymptotic_grid_step, radial_point_count, radial_grid_scale
        use nuclear_model_parameters_state, only: nuclear_model_parameter_count
        use transition_matrix_workspace, only: transition_option_flags
        use nucleus_data_input, only: read_nucleus_data

        ! Procedure interfaces
        use read_multipole_options_interface, only: read_multipole_options

        ! Module dependencies
        use radial_stencil_weights, only: initialize_radial_stencil_weights
        use radial_operations, only: initialize_radial_grid

        ! Procedure interfaces
        use transition_serial_orbitals, only: read_transition_orbitals
        implicit none (type, external)

        ! Arguments
        type(biorthogonal_pair), intent(in) :: pair
        type(terminal_report), intent(inout) :: report
        character(len=*) :: nucleus_file_path

        ! Local declarations
        ! Read the nuclear parameters from nucleus.nml.
        call read_nucleus_data (nucleus_file_path)
        ! The vacuum speed of light is the default. Custom settings can override the working value.
        call initialize_relativity(cfg_real("speed_of_light_au",vacuum_speed_of_light_au))
        use_first_order_csf_perturbation = .false.
        first_order_csf_cutoff = 0
        call read_multipole_options
        transition_option_flags = .false.
        ! The point nucleus defaults to at most 220 grid points. A finite nucleus uses the configured capacity.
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
        ! Derive the working tolerance from the accepted transformed-coordinate step.
        working_tolerance = transformed_grid_step**6
        ! Initialize quadrature weights and the common radial grid before loading the spinors.
        call initialize_radial_stencil_weights
        call initialize_radial_grid
        call begin_transition_report(report)
        call read_transition_orbitals(pair%transition_files(1)%orbitals, pair%transition_files(2)%orbitals)
    end subroutine read_transition_options
end module read_transition_options_interface
