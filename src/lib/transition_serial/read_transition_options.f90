! Read the multipole, radial-grid, and output options for the transition calculation.
module read_transition_options_interface
    use input_error_handling, only: flush_answer_prompt
    implicit none (type, external)

    ! Module interface
    private
    public :: read_transition_options
contains

    subroutine read_transition_options(nucleus_file_path, pair, names, report)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: input_unit, output_unit
        use, intrinsic :: iso_fortran_env, only: real64
        use grasp_parameters, only: max_radial_points
        use atomic_calculation_state, only: working_tolerance, max_radial_points, nuclear_charge, speed_of_light_au, &
            vacuum_speed_of_light_au
        use hamiltonian_correction_flags, only: use_first_order_csf_perturbation
        use biorthogonal_state_files, only: biorthogonal_pair
        use run_report, only: terminal_report
        use transition_line_report, only: begin_transition_report
        use calculation_input_defaults, only: nondefault_options_flag
        use first_order_csf_cutoffs, only: first_order_csf_cutoff
        use radial_grid_state, only: transformed_grid_step, asymptotic_grid_step, radial_point_count, radial_grid_scale
        use nuclear_model_parameters_state, only: nuclear_model_parameter_count
        use transition_matrix_workspace, only: transition_option_flags
        use yes_no_input, only: read_yes_no
        use nucleus_data_input, only: read_nucleus_data

        ! Procedure interfaces
        use read_multipole_options_interface, only: read_multipole_options

        ! Module dependencies
        use radial_stencil_weights, only: initialize_radial_stencil_weights
        use radial_grid_setup, only: initialize_radial_grid, write_radial_grid_parameters

        ! Procedure interfaces
        use transition_initial_wavefunction_input, only: read_initial_radial_wavefunctions
        use transition_final_wavefunction_input, only: read_final_radial_wavefunctions
        use calculate_biorthogonal_overlap_interface, only: calculate_biorthogonal_overlap
        implicit none (type, external)

        ! Arguments
        type(biorthogonal_pair), intent(in) :: pair
        character(*), intent(in) :: names(2)
        type(terminal_report), intent(inout) :: report
        character(len=*) :: nucleus_file_path

        ! Local declarations
        logical :: yes
        ! Read the nuclear parameters from nucleus.nml.
        call read_nucleus_data (nucleus_file_path)
        ! The vacuum speed of light is the default. Custom settings can override the working value.
        if (nondefault_options_flag /= 0) then
            write (output_unit, *) "The physical speed of light in"
            write (output_unit, '(1x,a,1x,es0.16e3,a)') " atomic units is", vacuum_speed_of_light_au, ";"
            yes = read_yes_no("revise this value? (y/n)")
            if (yes) then
                write (output_unit, *) "Enter speed_of_light_au in atomic units:"
                call flush_answer_prompt()
                read (input_unit, *) speed_of_light_au
                write (output_unit, "(a)") ""
            else
                speed_of_light_au = vacuum_speed_of_light_au
            end if
        else
            speed_of_light_au = vacuum_speed_of_light_au
        end if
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
        if (nondefault_options_flag /= 0) then
            write (output_unit, *) "The default radial grid parameters"
            write (output_unit, *) " for this case are:"
            call write_radial_grid_parameters(output_unit)
            yes = read_yes_no("revise these values? (y/n)")
            if (yes) then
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
        ! Derive the working tolerance from the accepted transformed-coordinate step.
        working_tolerance = transformed_grid_step**6
        ! Initialize quadrature weights and the common radial grid before loading the spinors.
        call initialize_radial_stencil_weights
        call initialize_radial_grid
        call begin_transition_report(report, pair, names)
        call read_initial_radial_wavefunctions (pair%transition_files(1)%orbitals, &
            report_progress=.true.)
        call read_final_radial_wavefunctions (pair%transition_files(2)%orbitals, &
            report_progress=.true.)

        ! Print the same-kappa overlaps as diagnostics.
        call calculate_biorthogonal_overlap

        return
    end subroutine read_transition_options
end module read_transition_options_interface
