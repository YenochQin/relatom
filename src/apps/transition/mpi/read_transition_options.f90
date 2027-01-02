! Read the multipole, radial-grid, and output options for the transition calculation.
module read_transition_options_interface
    use application_config, only: cfg_real
    use input_error_handling, only: fail_file_io
    use radial_config, only: apply_grid
    implicit none (type, external)

    ! Module interface
    private
    public :: read_transition_options
contains

    subroutine read_transition_options(pair, report)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use relativistic_parameters, only: initialize_relativity
        use mpi_relativity, only: verify_relativity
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
        use mpi_state, only: mpi_rank

        ! Procedure interfaces
        use read_multipole_options_interface, only: read_multipole_options

        ! Module dependencies
        use radial_stencil_weights, only: initialize_radial_stencil_weights
        use radial_operations, only: initialize_radial_grid

        ! Procedure interfaces
        use transition_initial_wavefunction_input, only: read_initial_radial_wavefunctions
        use transition_final_wavefunction_input, only: read_final_radial_wavefunctions
        implicit none (type, external)

        ! Arguments
        type(biorthogonal_pair), intent(in) :: pair
        type(terminal_report), intent(inout) :: report

        call initialize_relativity(cfg_real("speed_of_light_au",vacuum_speed_of_light_au))
        call verify_relativity()
        use_first_order_csf_perturbation = .false.
        first_order_csf_cutoff = 0
        ! Determine the multipolarity and parity of the transitions
        call read_multipole_options
        transition_option_flags = .false.
        ! Choose the radial grid parameters.
        if (nuclear_model_parameter_count == 0) then
            radial_grid_scale = exp((-65.0_real64/16.0_real64))/nuclear_charge
            transformed_grid_step = 0.5_real64**4
            radial_point_count = min(220,max_radial_points)
        else
            ! Finite nuclei use the full grid capacity and a scale proportional to 1/Z.
            radial_grid_scale = 2.0e-6_real64/nuclear_charge
            transformed_grid_step = 5.0e-2_real64
            radial_point_count = max_radial_points
        end if
        asymptotic_grid_step = 0.0_real64
        call apply_grid()
        if (radial_point_count < 1 .or. radial_point_count > max_radial_points) &
            call fail_file_io("Transition radial grid",1,"Invalid grid point count")
        ! Derive the numerical tolerance from the final, shared grid spacing.
        working_tolerance = transformed_grid_step**6
        call initialize_radial_stencil_weights
        ! Build the radial grid and its derivative arrays.
        call initialize_radial_grid
        if (mpi_rank == 0) call begin_transition_report(report)
        ! Load the initial state radial wavefunctions.
        call read_initial_radial_wavefunctions (pair%transition_files(1)%orbitals, &
            report_progress=.false.)
        ! Load the final state radial wavefunctions.
        call read_final_radial_wavefunctions (pair%transition_files(2)%orbitals, &
            report_progress=.false.)

    end subroutine read_transition_options
end module read_transition_options_interface
