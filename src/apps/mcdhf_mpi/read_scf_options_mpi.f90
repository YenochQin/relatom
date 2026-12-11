! Read and distribute the radial, orbital, and level options for the MPI SCF calculation.
module read_scf_options_mpi_interface
    use input_error_handling, only: flush_answer_prompt
    implicit none (type, external)

    ! Module interface
    private
    public :: read_scf_options_mpi
contains

    subroutine read_scf_options_mpi(extended_optimal_level, block_labels, nucleus_file_path, radial_file_path)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: input_unit, error_unit, output_unit
        use calculation_file_units, only: calculation_log_unit
        use, intrinsic :: iso_fortran_env, only: real64
        use grasp_parameters,    only: max_orbitals, max_radial_points
        use radial_node_count_settings, only: relative_extremum_cutoff
        use scf_damping_factors, only: orbital_damping_factors, mixing_damping_factors
        use atomic_calculation_state, only: working_tolerance, max_radial_points, selected_level_count, &
            maximum_scf_iterations, orbital_updates_per_scf_iteration, minimum_radial_solver_iterations, nuclear_charge, &
            speed_of_light_au, vacuum_speed_of_light_au
        use calculation_input_defaults, only: nondefault_options_flag
        use fixed_orbital_flags, only: is_orbital_fixed
        use radial_grid_state, only: transformed_grid_step, asymptotic_grid_step, radial_point_count, radial_grid_scale
        use orbital_inversion_flags, only: suppress_radial_inversion
        use rmcdhf_mcp_options, only: mcp_diagonal_only
        use mpi_state, only: mpi_bcast, mpi_comm_world, mpi_double_precision, mpi_error_code, mpi_integer, mpi_logical, mpi_rank
        use expected_orbital_nodes, only: expected_radial_node_counts
        use nuclear_model_parameters_state, only: nuclear_model_parameter_count
        use orbital_csf_basis, only: orbital_kappa, orbital_symmetry_labels, orbital_principal_n, orbital_count
        use scf_orthogonality_control, only: enforce_orbital_orthogonality
        use scf_iteration_state, only: orbital_self_consistency_errors, radial_solution_methods
        use radial_wavefunctions, only: max_orbitals
        use yes_no_input, only: read_yes_no
        use mpi_io_errors, only: terminal_abort => abort_input_mpi
        use mpi_nucleus_input, only: read_mpi_nucleus_data
        use radial_stencil_weights, only: initialize_radial_stencil_weights
        use radial_grid_setup, only: initialize_radial_grid, write_radial_grid_parameters
        use nuclear_coulomb_potential, only: calculate_nuclear_coulomb_potential
        use mpi_radial_wavefunction_file, only: read_mpi_radial_wavefunction_file

        ! Procedure interfaces
        use read_eol_average_options_mpi_interface, only: read_eol_average_options_mpi

        ! Module dependencies
        use integer_format, only: format_integer
        use subshell_label_selection, only: select_subshell_labels
        implicit none (type, external)

        ! Arguments
        logical, intent(out) :: extended_optimal_level
        character  :: nucleus_file_path*(*)
        character  :: radial_file_path*(*)
        character  :: block_labels(*)*8

        ! Local constants
        character(len=*), parameter :: routine_name = "read_scf_options_mpi"

        ! Local declarations
        integer :: radial_method_code, selected_subshell_index
        integer  :: selected_orbital_indices(max_orbitals)
        integer :: orbital_index, orbital_label_index, label_line_length, label_fragment_start, text_length, &
            & selected_subshell_count, selected_orbital_index
        real(real64) :: requested_orbital_damping, requested_mixing_damping
        logical :: setting_answer
        character :: orbital_label_line*80, number_text*20
        ! Read the nuclear parameters from nucleus.nml.
        call read_mpi_nucleus_data (nucleus_file_path)
        ! Set default speed of light and grid parameters
        speed_of_light_au = vacuum_speed_of_light_au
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
        ! Estimate the working tolerance from the radial grid step.
        working_tolerance = transformed_grid_step**6
        if (nondefault_options_flag /= 0) then

            if (mpi_rank == 0) then
                write (output_unit, "(A)") "Change the default speed of light or radial grid parameters? (y/n)"
                setting_answer = read_yes_no(abort_handler=terminal_abort)
                if (setting_answer) then
                    write (output_unit, '(1x,a,es0.16e3)') &
                        "Revise the speed of light? (y/n) Default in atomic units = ", vacuum_speed_of_light_au
                    setting_answer = read_yes_no(abort_handler=terminal_abort)
                    if (setting_answer) then
                        write (output_unit, *) "Enter speed_of_light_au in atomic units:"
                        call flush_answer_prompt()
                        read (input_unit, *) speed_of_light_au
                        write (output_unit, "(a)") ""
                    end if
                    ! Choose the radial grid parameters.
                    write (output_unit, *) "The default radial grid parameters for ",&
                        "this case are:"
                    call write_radial_grid_parameters(output_unit)
                    setting_answer = read_yes_no("revise these values? (y/n)", abort_handler=terminal_abort)
                    if (setting_answer) then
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
                        write (output_unit, "(A)") "Revised radial grid parameters"
                        call write_radial_grid_parameters(output_unit)
                    end if
                end if
                write(output_unit,'(a,es0.16e3)') " Revise the default working_tolerance? (y/n) Current value = ",working_tolerance
                setting_answer = read_yes_no(abort_handler=terminal_abort)
                if (setting_answer) then
                    write (output_unit,*) "Enter working_tolerance:"
                    call flush_answer_prompt()
                    read *, working_tolerance
                    write (output_unit, "(a)") ""
                    write (output_unit, '(1x,a,es0.16e3)') "Revised working_tolerance = ", working_tolerance
                end if
            end if

            call mpi_bcast (speed_of_light_au,   1, mpi_double_precision, 0,    &
                mpi_comm_world, mpi_error_code)
            call mpi_bcast (radial_grid_scale, 1, mpi_double_precision, 0,    &
                mpi_comm_world, mpi_error_code)
            call mpi_bcast (transformed_grid_step,   1, mpi_double_precision, 0,    &
                mpi_comm_world, mpi_error_code)
            call mpi_bcast (asymptotic_grid_step,  1, mpi_double_precision, 0,    &
                mpi_comm_world, mpi_error_code)
            call mpi_bcast (radial_point_count,   1, mpi_integer, 0, mpi_comm_world, mpi_error_code)
            call mpi_bcast (working_tolerance,  1, mpi_double_precision, 0,  &
                mpi_comm_world, mpi_error_code)
        end if
        ! Initialize the radial integration and derivative stencils.
        call initialize_radial_stencil_weights
        ! Build the radial grid and its derivative arrays.
        call initialize_radial_grid
        ! Tabulate the nuclear Coulomb potential multiplied by -r.
        call calculate_nuclear_coulomb_potential
        ! Load the subshell radial wavefunction estimates
        call read_mpi_radial_wavefunction_file (radial_file_path)
        ! Set some defaults
        relative_extremum_cutoff = 0.05_real64

        radial_solution_methods(:orbital_count) = 3
        suppress_radial_inversion(:orbital_count) = .true.
        orbital_damping_factors(:orbital_count) = 0.0_real64
        orbital_self_consistency_errors(:orbital_count) = 0.0_real64

        where (orbital_kappa(:orbital_count) < 0)
            expected_radial_node_counts(:orbital_count) = orbital_principal_n(:orbital_count) + orbital_kappa(:orbital_count)
        else where
            expected_radial_node_counts(:orbital_count) = orbital_principal_n(:orbital_count) - orbital_kappa(:orbital_count) - 1
        end where

        if (mcp_diagonal_only) error stop &
            "Each symmetry block requires an atomic state function. Regenerate the angular data with spin-angular."
        extended_optimal_level = .true.
        call read_eol_average_options_mpi (block_labels)

        if(mpi_rank == 0) then
            write (output_unit,*) "Enter the maximum number of self-consistent field iterations (maximum_scf_iterations):"
            call flush_answer_prompt()
            read (*,*) maximum_scf_iterations
            write (output_unit, "(a)") ""
            if (nondefault_options_flag==0) then
                write(calculation_log_unit,*) maximum_scf_iterations,"! Number of SCF cycles"
            end if
        end if
        call mpi_bcast (maximum_scf_iterations, 1, mpi_integer, 0, mpi_comm_world, mpi_error_code)
        ! Allow the user to modify other defaults
        if (nondefault_options_flag /= 0) then
            if(mpi_rank == 0) then
                setting_answer = read_yes_no("Modify other defaults?  (y/n)", abort_handler=terminal_abort)
            end if
            call mpi_bcast (setting_answer, 1, mpi_logical, 0, mpi_comm_world, mpi_error_code)
        else
            setting_answer = .false.
        end if

        if (.not.setting_answer) return
        ! Read the remaining SCF overrides on rank 0.
        if (mpi_rank == 0) then
            ! Select the convergence threshold.
            write (output_unit,*)"An oscillation in the large-component of the ",&
                "radial wavefunction is disregarded"
            write (output_unit, *) "for the purposes of node counting if its ", &
                "amplitude is less than 1/20 the"
            setting_answer = read_yes_no("maximum amplitude.   Revise this? (y/n)", abort_handler=terminal_abort)
            if (setting_answer) then
                do
                    write (output_unit, *) "Enter relative_extremum_cutoff as a fraction of the peak amplitude:"
                    call flush_answer_prompt()
                    read (*, *) relative_extremum_cutoff
                    write (output_unit, "(a)") ""
                    if (relative_extremum_cutoff <= 0.0_real64) then
                        write (error_unit, *) routine_name, ": This must exceed 0;"
                    else
                        exit
                    end if
                end do
            end if
            setting_answer = .false.
            ! Select radial integration methods for the varied orbitals.


            do radial_method_code = 1, 4

                do orbital_label_index = 1, orbital_count
                    if (.not.(radial_solution_methods(orbital_label_index)==radial_method_code .and. &
                        & .not.is_orbital_fixed(orbital_label_index))) cycle
                    write (output_unit, *) "Method ", radial_method_code, " is used for ", &
                        "integrating the radial differential ", &
                        "equation for subshells"
                    exit
                end do
                if (orbital_label_index > orbital_count) cycle

                label_line_length = 0
                do orbital_label_index = 1, orbital_count
                    if (radial_solution_methods(orbital_label_index)==radial_method_code .and. &
                        & .not.is_orbital_fixed(orbital_label_index)) then
                        label_fragment_start = label_line_length + 1
                        label_line_length = label_fragment_start
                        orbital_label_line(label_fragment_start:label_line_length) = " "
                        call format_integer (orbital_principal_n(orbital_label_index), number_text, text_length)
                        label_fragment_start = label_line_length + 1
                        label_line_length = label_fragment_start + text_length - 1
                        orbital_label_line(label_fragment_start:label_line_length) = number_text(1:text_length)
                        label_fragment_start = label_line_length + 1
                        if (orbital_kappa(orbital_label_index) < 0) then
                            label_line_length = label_fragment_start
                            orbital_label_line(label_fragment_start:label_line_length) = &
                                & orbital_symmetry_labels(orbital_label_index)(1:1)
                        else
                            label_line_length = label_fragment_start + 1
                            orbital_label_line(label_fragment_start:label_line_length) = &
                                & orbital_symmetry_labels(orbital_label_index)(1:2)
                        end if
                    end if
                    if (label_line_length <= 76) cycle
                    write (output_unit, *) orbital_label_line(1:label_line_length)
                    label_line_length = 0
                end do
                if (label_line_length<=0 .or. mpi_rank/=0) cycle
                write (output_unit, *) orbital_label_line(1:label_line_length)
            end do


            write (output_unit, *) "Select a different integration method for ",&
                "any subshell radial wavefunction?"
            setting_answer = read_yes_no(abort_handler=terminal_abort)
            if (setting_answer) then
                do radial_method_code = 1, 4
                    write (output_unit, *) "Method ", radial_method_code, ":"
                    call select_subshell_labels (selected_orbital_indices, selected_subshell_count)
                    do selected_subshell_index = 1, selected_subshell_count
                        selected_orbital_index = selected_orbital_indices(selected_subshell_index)
                        if (is_orbital_fixed(selected_orbital_index)) cycle
                        radial_solution_methods(selected_orbital_index) = radial_method_code
                    end do
                end do
            end if
            ! Select the orbitals for which radial inversion is suppressed.
            write (output_unit, *) "The first oscillation of the large component"

            if (any(suppress_radial_inversion(:orbital_count) .and. .not.is_orbital_fixed(:orbital_count))) then
                write (output_unit, *) "of the following radial wavefunctions ", &
                    "will be required to be positive"
                label_line_length = 0
                do orbital_index = 1, orbital_count
                    if (suppress_radial_inversion(orbital_index) .and. .not.is_orbital_fixed(orbital_index)) then
                        label_fragment_start = label_line_length + 1
                        label_line_length = label_fragment_start
                        orbital_label_line(label_fragment_start:label_line_length) = " "
                        call format_integer (orbital_principal_n(orbital_index), number_text, text_length)
                        label_fragment_start = label_line_length + 1
                        label_line_length = label_fragment_start + text_length - 1
                        orbital_label_line(label_fragment_start:label_line_length) = number_text(1:text_length)
                        label_fragment_start = label_line_length + 1
                        if (orbital_kappa(orbital_index) < 0) then
                            label_line_length = label_fragment_start
                            orbital_label_line(label_fragment_start:label_line_length) = orbital_symmetry_labels(orbital_index)(1:1)
                        else
                            label_line_length = label_fragment_start + 1
                            orbital_label_line(label_fragment_start:label_line_length) = orbital_symmetry_labels(orbital_index)(1:2)
                        end if
                    end if
                    if (label_line_length <= 76) cycle
                    write (output_unit, *) orbital_label_line(1:label_line_length)
                    label_line_length = 0
                end do
                if (label_line_length > 0) write (output_unit, *) orbital_label_line(1:label_line_length)
                write (output_unit, *) "Revise this?"
            else
                write (output_unit, *) "of all radial wavefunctions will be required ", &
                    "to be positive.   Revise this?"
            end if
            setting_answer = read_yes_no(abort_handler=terminal_abort)
            if (setting_answer) then
                write(output_unit,*)"Suppressing enforcement of positive first ",&
                    "oscillation:"
                call select_subshell_labels (selected_orbital_indices, selected_subshell_count)
                do selected_subshell_index = 1, selected_subshell_count
                    selected_orbital_index = selected_orbital_indices(selected_subshell_index)
                    if (is_orbital_fixed(selected_orbital_index)) cycle
                    suppress_radial_inversion(selected_orbital_index) = .true.
                end do
            end if
            ! Set the radial orbital damping factors.
            if (any(orbital_damping_factors(:orbital_count)/=0.0_real64 .and. .not.is_orbital_fixed(:orbital_count))) then
                write (output_unit, *) "Subshell damping factors have ", &
                    "been set.   Revise these?"
            else
                write (output_unit, *) "Set damping factors for subshell ", &
                    "radial wavefunctions?"
            end if
            setting_answer = read_yes_no(abort_handler=terminal_abort)
            if (setting_answer) then
                write (output_unit, *) "Different damping factors for ", &
                    "different subshell radial wavefunction?"
                setting_answer = read_yes_no(abort_handler=terminal_abort)
                if (setting_answer) then
                    do
                        write (output_unit, *) "Enter requested_orbital_damping between -1 and 1, excluding zero."
                        write (output_unit, *) "A positive factor can decrease near convergence."
                        write (output_unit, *) "A negative factor keeps its magnitude fixed."
                        call flush_answer_prompt()
                        read (*, *) requested_orbital_damping
                        write (output_unit, "(a)") ""
                        if (abs(requested_orbital_damping)==0.0_real64 .or. abs(requested_orbital_damping)>=1.0_real64) then
                            write (error_unit, *) routine_name, ": Value out of range ..."
                            cycle
                        end if
                        call select_subshell_labels (selected_orbital_indices, selected_subshell_count)
                        do selected_subshell_index = 1, selected_subshell_count
                            selected_orbital_index = selected_orbital_indices(selected_subshell_index)
                            if (is_orbital_fixed(selected_orbital_index)) cycle
                            orbital_damping_factors(selected_orbital_index) = requested_orbital_damping
                        end do
                        exit
                    end do
                else
                    do
                        write (output_unit, *) "Enter requested_orbital_damping between -1 and 1, excluding zero."
                        write (output_unit, *) "A positive factor can decrease near convergence."
                        write (output_unit, *) "A negative factor keeps its magnitude fixed."
                        call flush_answer_prompt()
                        read (*, *) requested_orbital_damping
                        write (output_unit, "(a)") ""
                        if (abs(requested_orbital_damping)==0.0_real64 .or. abs(requested_orbital_damping)>=1.0_real64) then
                            write (error_unit, *) routine_name, ": Value out of range ..."
                            cycle
                        end if
                        where (.not.is_orbital_fixed(:orbital_count))
                            orbital_damping_factors(:orbital_count) = requested_orbital_damping
                        end where
                        exit
                    end do
                end if
            end if
            ! Set the eigenvector damping factors.
            write (output_unit, *) "Set damping factors for the ", &
                "eigenvectors?"
            setting_answer = read_yes_no(abort_handler=terminal_abort)
            if (setting_answer) then
                write (output_unit, *) "Different damping factors ", &
                    "for each eigenvector?"
                setting_answer = read_yes_no(abort_handler=terminal_abort)
                if (setting_answer) then
                    write (output_unit, *) "Enter a mixing damping factor for"
                    call format_integer (selected_level_count, orbital_label_line, text_length)
                    write (output_unit, *) " each of the "//orbital_label_line(1:text_length)//" levels :"
                    call flush_answer_prompt()
                    read (*, *) (mixing_damping_factors(orbital_index),orbital_index=1,selected_level_count)
                    write (output_unit, "(a)") ""
                else
                    write (output_unit, *) "Enter requested_mixing_damping for all selected levels:"
                    call flush_answer_prompt()
                    read (*, *) requested_mixing_damping
                    write (output_unit, "(a)") ""
                    mixing_damping_factors(:selected_level_count) = requested_mixing_damping
                end if
            end if
            ! Set the number of extra orbital updates per SCF iteration.
            write (output_unit, *) "After each orbital sweep, update the least self-consistent orbitals again."
            write (output_unit, *) "Revise orbital_updates_per_scf_iteration = ", orbital_updates_per_scf_iteration, "? (y/n)"
            setting_answer = read_yes_no(abort_handler=terminal_abort)
            if (setting_answer) then
                write (output_unit, *) "Enter orbital_updates_per_scf_iteration:"
                call flush_answer_prompt()
                read (*, *) orbital_updates_per_scf_iteration
                write (output_unit, "(a)") ""
            end if
            ! Set the lower bound on the radial solver iteration limit.
            write (output_unit, *) "The radial solver iteration limit is the larger of minimum_radial_solver_iterations"
            write (output_unit, *) "and three times the principal quantum number."
            write (output_unit, *) "Revise minimum_radial_solver_iterations = ", minimum_radial_solver_iterations, "? (y/n)"
            setting_answer = read_yes_no(abort_handler=terminal_abort)
            if (setting_answer) then
                write (output_unit, *) "Enter minimum_radial_solver_iterations:"
                call flush_answer_prompt()
                read (*, *) minimum_radial_solver_iterations
                write (output_unit, "(a)") ""
            end if
            ! Orthogonalisation
            if (enforce_orbital_orthogonality) then
                write (output_unit, *) "Subshell radial wavefunctions will be ", &
                    "Schmidt orthogonalised immediately"
                write (output_unit, *) "following their estimation to all ", &
                    "functions with poorer self-consistency."
                setting_answer = read_yes_no("Revise this? (y/n)", abort_handler=terminal_abort)
                if (setting_answer) enforce_orbital_orthogonality = .false.
            else
                write (output_unit, *) "Subshell radial wavefunctions will be ", &
                    "Schmidt orthogonalised at the end of"
                setting_answer = read_yes_no("each self-consistent field iteration. Revise this? (y/n)", &
                    abort_handler=terminal_abort)
                if (setting_answer) enforce_orbital_orthogonality = .true.
            end if
        end if

        call mpi_bcast (relative_extremum_cutoff,  1, mpi_double_precision, 0,            &
            mpi_comm_world, mpi_error_code)
        call mpi_bcast (radial_solution_methods, orbital_count, mpi_integer, 0, mpi_comm_world, mpi_error_code)
        call mpi_bcast (suppress_radial_inversion, orbital_count, mpi_logical, 0, mpi_comm_world, mpi_error_code)
        call mpi_bcast (orbital_damping_factors,  orbital_count, mpi_double_precision, 0,            &
            mpi_comm_world, mpi_error_code)
        call mpi_bcast (mixing_damping_factors, selected_level_count, mpi_double_precision, 0,          &
            mpi_comm_world, mpi_error_code)
        call mpi_bcast (orbital_updates_per_scf_iteration, 1, mpi_integer, 0, mpi_comm_world, mpi_error_code)
        call mpi_bcast (minimum_radial_solver_iterations, 1, mpi_integer, 0, mpi_comm_world, mpi_error_code)
        call mpi_bcast (enforce_orbital_orthogonality, 1, mpi_logical, 0, mpi_comm_world, mpi_error_code)

        return
    end subroutine read_scf_options_mpi
end module read_scf_options_mpi_interface
