! Set up the nuclear and radial data and choose the interactions included in the CI Hamiltonian.
module read_ci_options_interface
    use input_error_handling, only: flush_answer_prompt
    implicit none (type, external)

    ! Module interface
    private
    public :: read_ci_options, write_ci_restart_header
contains

    subroutine read_ci_options (nucleus_file_path, radial_file_path, block_labels)
        ! Module dependencies
        use calculation_file_units, only: calculation_log_unit
        use, intrinsic :: iso_fortran_env, only: real64, input_unit, output_unit
        use grasp_parameters,   only: max_radial_points
        use hamiltonian_correction_flags, only: use_first_order_csf_perturbation, include_normal_mass_shift, &
            estimate_self_energy, include_specific_mass_shift, include_transverse_interaction, include_vacuum_polarization
        use atomic_calculation_state,           only: vacuum_speed_of_light_au, speed_of_light_au, nuclear_charge, &
            working_tolerance
        use calculation_input_defaults, only: nondefault_options_flag
        use radial_grid_state, only: radial_point_count, &
            radial_grid_scale, transformed_grid_step, asymptotic_grid_step
        use hamiltonian_symmetry_blocks, only: csf_counts_by_block, symmetry_block_count
        use csf_block_cutoffs, only: csf_cutoff_by_block
        use breit_frequency_scale, only: transverse_photon_frequency_scale
        use qed_orbital_cutoffs, only: self_energy_max_principal_n
        use input_error_handling, only: fail_input_io
        use yes_no_input, only: read_yes_no
        use nuclear_coulomb_potential, only: calculate_nuclear_coulomb_potential
        use radial_grid_setup, only: initialize_radial_grid
        use nucleus_data_input, only: read_nucleus_data
        use radial_stencil_weights, only: initialize_radial_stencil_weights
        use radial_wavefunction_input, only: read_radial_wavefunction_file
        implicit none (type, external)

        ! Arguments
        character(len=*) :: nucleus_file_path, radial_file_path
        character(len=8) ::  block_labels(*)

        ! Local declarations
        logical :: scale_transverse_frequencies
        logical :: revise_speed_of_light
        integer :: symmetry_block_index, cutoff_block_index, requested_csf_cutoff, input_status
        ! Load the nuclear and isotope parameters for the CI Hamiltonian.
        call read_nucleus_data (nucleus_file_path)
        ! Allow the default speed of light to be overridden for this calculation.
        if (nondefault_options_flag /= 0) then
            write (output_unit, '(1x,a,es0.16e3,a)') "Revise the physical speed of light (",vacuum_speed_of_light_au,   &
                " atomic units)? (y/n)"
            revise_speed_of_light = read_yes_no ()
            if (revise_speed_of_light) then
                write (output_unit,*) "Enter speed_of_light_au in atomic units:"
                call flush_answer_prompt()
                read *,speed_of_light_au
                write (output_unit, "(a)") ""
            else
                speed_of_light_au = vacuum_speed_of_light_au
            end if
        else
            speed_of_light_au = vacuum_speed_of_light_au
        end if
        ! Select any first-order partition of the CSF basis.
        if (nondefault_options_flag /= 0) then
            write (output_unit,*) "Treat contributions of some configuration state functions",            &
                " as first-order perturbations?"
            use_first_order_csf_perturbation = read_yes_no ()
        else
            use_first_order_csf_perturbation = .false.
        end if

        ! Set the cutoff for first-order CSF interactions in each symmetry block.

        if (.not. use_first_order_csf_perturbation) then
            ! Use the entire block when first-order restrictions are disabled.
            do symmetry_block_index = 1, symmetry_block_count
                csf_cutoff_by_block(symmetry_block_index) = csf_counts_by_block(symmetry_block_index)
            end do
        else

            ! Read the first-order cutoff for each symmetry block.
            write (output_unit,*) "There are ", symmetry_block_count, " symmetry blocks:"
            write (output_unit,*) "Block index, angular momentum J/parity, configuration state function count"
            do symmetry_block_index = 1, symmetry_block_count
                write (output_unit,*) symmetry_block_index, trim(block_labels(symmetry_block_index)), &
                    & csf_counts_by_block(symmetry_block_index)
            end do

            write (output_unit,*)
            write (output_unit,*) &
                "For each block, enter requested_csf_cutoff, the number of variational configuration state functions."
            do cutoff_block_index = 1, symmetry_block_count
                write (output_unit,*) "Block ", cutoff_block_index, "  csf_counts_by_block = ", &
                    csf_counts_by_block(cutoff_block_index) &
                    , "  J/parity = ", trim(block_labels(cutoff_block_index))
                do
                    call flush_answer_prompt()
                    read (input_unit,*) requested_csf_cutoff
                    write (output_unit, "(a)") ""
                    if (requested_csf_cutoff >= 0 .and. requested_csf_cutoff <= csf_counts_by_block(cutoff_block_index)) exit
                    write (output_unit,*) "Enter requested_csf_cutoff between 0 and ", &
                        csf_counts_by_block(cutoff_block_index), " (inclusive):"
                end do
                csf_cutoff_by_block(cutoff_block_index) = requested_csf_cutoff
                write(calculation_log_unit,*) requested_csf_cutoff,"! requested_csf_cutoff for block",cutoff_block_index
            end do
        end if

        ! Select the Breit interaction and optional frequency scaling.
        include_transverse_interaction = read_yes_no("Include the transverse photon interaction? (y/n)")
        scale_transverse_frequencies = read_yes_no("Modify all transverse photon frequencies? (y/n)")
        if (scale_transverse_frequencies) then
            write (output_unit,*) "Enter transverse_photon_frequency_scale:"
            call flush_answer_prompt()
            read *, transverse_photon_frequency_scale
            write (output_unit, "(a)") ""
        else
            transverse_photon_frequency_scale = 1.0_real64
        end if
        ! Select the remaining mass-shift and QED corrections.
        include_vacuum_polarization = read_yes_no("Include vacuum polarization? (y/n)")

        include_normal_mass_shift = read_yes_no("Include the normal mass shift? (y/n)")

        include_specific_mass_shift = read_yes_no("Include the specific mass shift? (y/n)")

        estimate_self_energy = read_yes_no("Estimate self-energy? (y/n)")
        if (estimate_self_energy.eqv..true.) then
            write (output_unit,*)                                             &
                "Enter self_energy_max_principal_n, the largest principal quantum number for the self-energy estimate."
            write (output_unit,*) "Enter an integer from 0 to 8."
            call flush_answer_prompt()
            read (*, *, iostat=input_status) self_energy_max_principal_n
            write (output_unit, "(a)") ""
            if (input_status /= 0) call fail_input_io(input_status, -1, "RCI self-energy cutoff")
            if (self_energy_max_principal_n < 0 .or. self_energy_max_principal_n > 8) &
                call fail_input_io(0, -1, "RCI self-energy cutoff must be between 0 and 8")
        else
            self_energy_max_principal_n = -1
        end if

        if (include_transverse_interaction) then
            write(calculation_log_unit,"(a)") "y            ! Transverse photon interaction?"
        else
            write(calculation_log_unit,"(a)") "n            ! Transverse photon interaction?"
        end if
        if (scale_transverse_frequencies) then
            write(calculation_log_unit,"(a)") "y            ! Modify photon frequencies?"
            write (calculation_log_unit, '(1x,es0.16e3,1x,a)') transverse_photon_frequency_scale,"! Scale factor"
        else
            write(calculation_log_unit,"(a)") "n            ! Modify photon frequencies?"
        end if
        if (include_vacuum_polarization) then
            write(calculation_log_unit,"(a)") "y            ! Vacuum polarization?"
        else
            write(calculation_log_unit,"(a)") "n            ! Vacuum polarization?"
        end if
        if (include_normal_mass_shift) then
            write(calculation_log_unit,"(a)") "y            ! Normal mass shift?"
        else
            write(calculation_log_unit,"(a)") "n            ! Normal mass shift?"
        end if
        if (include_specific_mass_shift) then
            write(calculation_log_unit,"(a)") "y            ! Specific mass shift?"
        else
            write(calculation_log_unit,"(a)") "n            ! Specific mass shift?"
        end if
        if (estimate_self_energy) then
            write(calculation_log_unit,"(a)") "y            ! Self energy?"
            write(calculation_log_unit,*) self_energy_max_principal_n, "! Largest principal quantum number for self energy"
        else
            write(calculation_log_unit,"(a)") "n            ! Self energy?"
        end if
        ! Set the default radial grid parameters.
        radial_grid_scale = 2.0e-6_real64/nuclear_charge
        transformed_grid_step = 5.0e-2_real64
        radial_point_count = max_radial_points
        asymptotic_grid_step = 0.0_real64
        ! Estimate the working tolerance from the radial grid step.
        working_tolerance = transformed_grid_step**6
        ! Initialize the radial integration and derivative stencils.
        call initialize_radial_stencil_weights
        ! Build the radial grid and its derivative arrays.
        call initialize_radial_grid
        ! Compute the radial nuclear Coulomb potential multiplied by -r.
        call calculate_nuclear_coulomb_potential
        ! Load the radial wavefunctions
        call read_radial_wavefunction_file (radial_file_path)
    end subroutine read_ci_options

    subroutine write_ci_restart_header()
        use atomic_calculation_state, only: nuclear_charge, nuclear_mass_in_electron_masses, speed_of_light_au
        use hamiltonian_symmetry_blocks, only: symmetry_block_count
        use orbital_csf_basis, only: orbital_count, orbital_energy_parameters, orbital_origin_exponents
        use radial_wavefunctions, only: orbitals => current_radial_orbitals
        use nuclear_model_parameters_state, only: nuclear_model_parameter_count, nuclear_model_parameters
        use nuclear_potential_state, only: negative_radius_times_potential, first_grid_index_beyond_fermi_c
        use radial_grid_state, only: radial_point_count, radial_grid, radial_grid_derivative, radial_derivative_over_radius, &
            radial_grid_scale, transformed_grid_step, asymptotic_grid_step
        use ci_restart_units, only: restart_matrix_unit
        use csf_block_cutoffs, only: csf_cutoff_by_block
        use hamiltonian_correction_flags, only: use_first_order_csf_perturbation, include_normal_mass_shift, &
            include_specific_mass_shift, include_transverse_interaction, include_vacuum_polarization
        use breit_frequency_scale, only: transverse_photon_frequency_scale
        use rci_restart_records, only: write_rci_restart_identity

        integer :: record_item_index, stored_grid_point_count, orbital_index

        call write_rci_restart_identity(restart_matrix_unit)
        ! Write the nuclear parameters and the radial nuclear potential to the restart file.
        write (restart_matrix_unit) nuclear_charge, nuclear_mass_in_electron_masses
        write (restart_matrix_unit) nuclear_model_parameter_count,(nuclear_model_parameters(record_item_index), &
            & record_item_index = 1, nuclear_model_parameter_count)
        write (restart_matrix_unit) radial_point_count, (negative_radius_times_potential(record_item_index), &
            & record_item_index = 1, radial_point_count), &
            & first_grid_index_beyond_fermi_c
        ! Write the Hamiltonian options and per-block CSF cutoffs.
        write (restart_matrix_unit) speed_of_light_au, use_first_order_csf_perturbation, &
            (csf_cutoff_by_block(record_item_index), &
            record_item_index = 1, &
            & symmetry_block_count),            &
            include_transverse_interaction, transverse_photon_frequency_scale, include_vacuum_polarization, &
                include_normal_mass_shift, include_specific_mass_shift
        ! Write the radial grid and its derivative arrays.
        stored_grid_point_count = radial_point_count + 10
        write (restart_matrix_unit) radial_grid_scale, transformed_grid_step, asymptotic_grid_step, &
            & (radial_grid(record_item_index), record_item_index = 1, stored_grid_point_count), &
            (radial_grid_derivative(record_item_index), record_item_index = 1, stored_grid_point_count), &
            & (radial_derivative_over_radius(record_item_index), record_item_index = 1, stored_grid_point_count)
        ! Write two records per orbital. Prior records form the seven-record restart header.
        do orbital_index = 1, orbital_count
            write (restart_matrix_unit) orbital_energy_parameters(orbital_index), orbital_origin_exponents(orbital_index), &
                & orbitals%origin_parameters(orbital_index), &
                & orbitals%last_grid_index(orbital_index)
            write (restart_matrix_unit) (orbitals%large_components(record_item_index,orbital_index), record_item_index = 1, &
                & orbitals%last_grid_index(orbital_index)), &
                (orbitals%small_components(record_item_index,orbital_index) &
                & , record_item_index = 1, orbitals%last_grid_index(orbital_index))
        end do
    end subroutine write_ci_restart_header
end module read_ci_options_interface
