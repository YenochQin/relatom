! Read the multipole, radial-grid, and output options for the transition calculation.
module read_transition_options_interface
    use mpi_io_errors, only: check_mpi_status
    use input_error_handling, only: flush_answer_prompt, fail_input_answer, fail_file_io
    implicit none (type, external)

    ! Module interface
    private
    public :: read_transition_options
contains

    subroutine read_transition_options(pair, names, report)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: input_unit, output_unit
        use, intrinsic :: iso_fortran_env, only: real64
        use atomic_calculation_state, only: working_tolerance, nuclear_charge, speed_of_light_au, vacuum_speed_of_light_au
        use grasp_parameters, only: max_radial_points
        use biorthogonal_state_files, only: biorthogonal_pair
        use run_report, only: terminal_report
        use transition_line_report, only: begin_transition_report
        use calculation_input_defaults, only: nondefault_options_flag
        use first_order_csf_cutoffs, only: first_order_csf_cutoff, use_first_order_csf_perturbation
        use radial_grid_state, only: transformed_grid_step, asymptotic_grid_step, radial_point_count, radial_grid_scale
        use nuclear_model_parameters_state, only: nuclear_model_parameter_count
        use transition_matrix_workspace, only: transition_option_flags
        use mpi_state, only: mpi_bcast, mpi_comm_world, mpi_double_precision, mpi_error_code, mpi_integer, mpi_rank
        use yes_no_input, only: read_yes_no
        use mpi_io_errors, only: terminal_abort => abort_input_mpi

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

        ! Local declarations
        integer :: status
        logical :: revise_speed_of_light
        logical :: revise_radial_grid
        ! Rank zero reads changes to the speed of light and broadcasts its choice.
        if (nondefault_options_flag /= 0) then
            if (mpi_rank == 0) then
                write (output_unit, *)  "The physical speed of light in"
                write (output_unit, '(1x,a,1x,es0.16e3,a)') " atomic units is",vacuum_speed_of_light_au,";"
                write (output_unit, *)  " revise this value?"
                revise_speed_of_light = read_yes_no(abort_handler=terminal_abort)
                if (revise_speed_of_light) then
                    write (output_unit, *)  "Enter speed_of_light_au in atomic units:"
                    call flush_answer_prompt()
                    read(input_unit,*,iostat=status) speed_of_light_au
                    if (status /= 0) call fail_input_answer(status,"speed_of_light_au",terminal_abort)
                    write (output_unit, "(a)") ""
                else
                    speed_of_light_au = vacuum_speed_of_light_au
                end if
            end if
            call mpi_bcast(speed_of_light_au,1,mpi_double_precision,0,mpi_comm_world,mpi_error_code)
            call check_mpi_status(mpi_error_code,"bcast speed_of_light_au")
        else
            speed_of_light_au = vacuum_speed_of_light_au
        end if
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
        if (nondefault_options_flag /= 0) then
            if (mpi_rank == 0) then
                write (output_unit, *) "The default radial grid parameters"
                write (output_unit, *) " for this case are:"
                call write_radial_grid_parameters(output_unit)
                revise_radial_grid = read_yes_no("revise these values? (y/n)", abort_handler=terminal_abort)
                if (revise_radial_grid) then
                    write (output_unit, *) "Enter radial_grid_scale (Bohr radii):"
                    call flush_answer_prompt()
                    read(input_unit,*,iostat=status) radial_grid_scale
                    if (status /= 0) call fail_input_answer(status,"radial_grid_scale",terminal_abort)
                    write (output_unit, "(a)") ""
                    write (output_unit, *) "Enter transformed_grid_step (dimensionless):"
                    call flush_answer_prompt()
                    read(input_unit,*,iostat=status) transformed_grid_step
                    if (status /= 0) call fail_input_answer(status,"transformed_grid_step",terminal_abort)
                    write (output_unit, "(a)") ""
                    write (output_unit, *) "Enter asymptotic_grid_step (Bohr radii, zero for an exponential grid):"
                    call flush_answer_prompt()
                    read(input_unit,*,iostat=status) asymptotic_grid_step
                    if (status /= 0) call fail_input_answer(status,"asymptotic_grid_step",terminal_abort)
                    write (output_unit, "(a)") ""
                    write (output_unit, *) "Enter radial_point_count (number of grid points):"
                    call flush_answer_prompt()
                    read(input_unit,*,iostat=status) radial_point_count
                    if (status /= 0) call fail_input_answer(status,"radial_point_count",terminal_abort)
                    write (output_unit, "(a)") ""
                end if
            end if
            call mpi_bcast(radial_grid_scale,1,mpi_double_precision,0,mpi_comm_world,mpi_error_code)
            call check_mpi_status(mpi_error_code,"bcast radial_grid_scale")
            call mpi_bcast(transformed_grid_step,1,mpi_double_precision,0,mpi_comm_world,mpi_error_code)
            call check_mpi_status(mpi_error_code,"bcast transformed_grid_step")
            call mpi_bcast(asymptotic_grid_step,1,mpi_double_precision,0,mpi_comm_world,mpi_error_code)
            call check_mpi_status(mpi_error_code,"bcast asymptotic_grid_step")
            call mpi_bcast (radial_point_count, 1, mpi_integer, 0, mpi_comm_world, mpi_error_code)
            call check_mpi_status(mpi_error_code,"bcast radial_point_count")
        end if
        if (radial_point_count < 1 .or. radial_point_count > max_radial_points) &
            call fail_file_io("Transition radial grid",1,"Invalid grid point count")
        ! Derive the numerical tolerance from the final, shared grid spacing.
        working_tolerance = transformed_grid_step**6
        call initialize_radial_stencil_weights
        ! Build the radial grid and its derivative arrays.
        call initialize_radial_grid
        if (mpi_rank == 0) call begin_transition_report(report, pair, names)
        ! Load the initial state radial wavefunctions.
        call read_initial_radial_wavefunctions (pair%transition_files(1)%orbitals, &
            report_progress=.false.)
        ! Load the final state radial wavefunctions.
        call read_final_radial_wavefunctions (pair%transition_files(2)%orbitals, &
            report_progress=.false.)

        ! Construct the radial overlap matrix.
        call calculate_biorthogonal_overlap

        return
    end subroutine read_transition_options
end module read_transition_options_interface
