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
        use, intrinsic :: iso_fortran_env, only: real64, output_unit
        use rci_csf_block_reader, only: read_csf_zero_order_counts
        use mpi_csf_collectives, only: require_collective_success
        use grasp_parameters,   only: max_radial_points
        use first_order_csf_cutoffs, only: use_first_order_csf_perturbation
        use hamiltonian_correction_flags, only: include_normal_mass_shift, estimate_self_energy, include_specific_mass_shift, &
            include_transverse_interaction, include_vacuum_polarization
        use atomic_calculation_state,           only: vacuum_speed_of_light_au, speed_of_light_au, nuclear_charge, &
            working_tolerance
        use calculation_input_defaults, only: nondefault_options_flag
        use radial_grid_state, only: radial_point_count, &
            radial_grid_scale, transformed_grid_step, asymptotic_grid_step
        use hamiltonian_symmetry_blocks, only: csf_counts_by_block, symmetry_block_count
        use rci_csf_cutoffs, only: csf_cutoff_by_block
        use breit_frequency_scale, only: transverse_photon_frequency_scale
        use qed_orbital_cutoffs, only: self_energy_max_principal_n
        use input_error_handling, only: fail_input_io
        use mpi_io_errors, only: abort_input_mpi
        use mpi_state, only: mpi_bcast, mpi_comm_world, mpi_double_precision, mpi_error_code, mpi_integer, mpi_logical, mpi_rank
        use mpi_nucleus_input, only: read_mpi_nucleus_data
        use mpi_radial_wavefunction_file, only: read_mpi_radial_wavefunction_file
        use yes_no_input, only: read_yes_no
        use mpi_io_errors, only: terminal_abort => abort_input_mpi
        use nuclear_coulomb_potential, only: calculate_nuclear_coulomb_potential
        use radial_grid_setup, only: initialize_radial_grid
        use radial_stencil_weights, only: initialize_radial_stencil_weights
        implicit none (type, external)

        ! Arguments
        character(len=*) :: nucleus_file_path, radial_file_path
        character(len=8) ::  block_labels(*)

        ! Local declarations
        logical :: scale_transverse_frequencies
        logical :: revise_speed_of_light
        integer :: i, input_status
        ! Load the nuclear and isotope parameters for the CI Hamiltonian.
        if (mpi_rank == 0) write (output_unit, "(a)") "Reading nuclear data"
        call read_mpi_nucleus_data (nucleus_file_path)
        ! Read any change to the speed of light on rank 0 and broadcast it.
        if (nondefault_options_flag /= 0) then
            if (mpi_rank == 0) then
                write (output_unit, '(1x,a,es0.16e3,a)') "Revise the speed of light (",vacuum_speed_of_light_au,  &
                    " atomic units)? (y/n)"
                revise_speed_of_light = read_yes_no(abort_handler=terminal_abort)
                if (revise_speed_of_light) then
                    write (output_unit,*) "Enter speed_of_light_au in atomic units:"
                    call flush_answer_prompt()
                    read *,speed_of_light_au
                    write (output_unit, "(a)") ""
                else
                    speed_of_light_au = vacuum_speed_of_light_au
                end if
            end if
            call mpi_bcast (speed_of_light_au, 1, mpi_double_precision, 0, &
                mpi_comm_world, mpi_error_code)
        else
            speed_of_light_au = vacuum_speed_of_light_au
        end if
        ! Select the CSF partition independently of the default physical settings.
        input_status = 0
        if (mpi_rank == 0) then
            use_first_order_csf_perturbation = read_yes_no( &
                "Use zero-first partition from CSF header? (y/n)", abort_handler=terminal_abort)
            write (calculation_log_unit,"(A)") merge("y", "n", use_first_order_csf_perturbation) &
                & //"            ! Use zero-first partition from descriptor header"
            if (use_first_order_csf_perturbation) call read_csf_zero_order_counts(csf_cutoff_by_block, input_status)
        end if
        call require_collective_success(input_status)
        call mpi_bcast (use_first_order_csf_perturbation, 1, mpi_logical, 0, mpi_comm_world, mpi_error_code)
        if (use_first_order_csf_perturbation) then
            call mpi_bcast (csf_cutoff_by_block, symmetry_block_count, mpi_integer, 0, mpi_comm_world, mpi_error_code)
        else
            csf_cutoff_by_block = csf_counts_by_block(1:symmetry_block_count)
        end if

        ! Select the Breit interaction and optional frequency scaling.
        if (mpi_rank == 0) then
            include_transverse_interaction = read_yes_no( &
                "Include the transverse photon interaction? (y/n)", abort_handler=terminal_abort)
            scale_transverse_frequencies = read_yes_no( &
                "Modify all transverse photon frequencies? (y/n)", abort_handler=terminal_abort)
            if (scale_transverse_frequencies) then
                write (output_unit,*) "Enter transverse_photon_frequency_scale:"
                call flush_answer_prompt()
                read *, transverse_photon_frequency_scale
                write (output_unit, "(a)") ""
            else
                transverse_photon_frequency_scale = 1.0_real64
            end if
        end if
        call mpi_bcast (include_transverse_interaction, 1, mpi_logical, 0, mpi_comm_world, mpi_error_code)
        call mpi_bcast (transverse_photon_frequency_scale, 1, mpi_double_precision, 0,            &
            mpi_comm_world, mpi_error_code)
        ! Select the remaining mass-shift and QED corrections.
        if (mpi_rank == 0) then
            include_vacuum_polarization = read_yes_no("Include vacuum polarization? (y/n)", abort_handler=terminal_abort)

            include_normal_mass_shift = read_yes_no("Include the normal mass shift? (y/n)", abort_handler=terminal_abort)

            include_specific_mass_shift = read_yes_no("Include the specific mass shift? (y/n)", abort_handler=terminal_abort)

            estimate_self_energy = read_yes_no("Estimate self-energy? (y/n)", abort_handler=terminal_abort)
            if (estimate_self_energy.eqv..true.) then
                write (output_unit,*)                                           &
                    "Enter self_energy_max_principal_n (largest n for the self-energy estimate)."
                write (output_unit,*) "Enter an integer from 0 to 8."
                call flush_answer_prompt()
                read (*, *, iostat=input_status) self_energy_max_principal_n
                write (output_unit, "(a)") ""
                if (input_status /= 0) call fail_input_io(input_status, -1, "RCI self-energy cutoff", abort_input_mpi)
                if (self_energy_max_principal_n < 0 .or. self_energy_max_principal_n > 8) &
                    call fail_input_io(0, -1, "RCI self-energy cutoff must be between 0 and 8", abort_input_mpi)
            else
                self_energy_max_principal_n = -1
            end if

            if (include_transverse_interaction) then
                write(calculation_log_unit,"(a)")"y            ! Transverse photon interaction?"
            else
                write(calculation_log_unit,"(a)")"n            ! Transverse photon interaction?"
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
        end if

        call mpi_bcast (include_vacuum_polarization,  1, mpi_logical, 0, mpi_comm_world, mpi_error_code)
        call mpi_bcast (include_normal_mass_shift, 1, mpi_logical, 0, mpi_comm_world, mpi_error_code)
        call mpi_bcast (include_specific_mass_shift, 1, mpi_logical, 0, mpi_comm_world, mpi_error_code)
        call mpi_bcast (estimate_self_energy,  1, mpi_logical, 0, mpi_comm_world, mpi_error_code)
        call mpi_bcast (self_energy_max_principal_n, 1, mpi_integer, 0, mpi_comm_world, mpi_error_code)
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
        call read_mpi_radial_wavefunction_file (radial_file_path)
    end subroutine read_ci_options

    subroutine write_ci_restart_header()
        use, intrinsic :: iso_fortran_env, only: int64
        use mpi_state, only: mpi_bcast, mpi_comm_world, mpi_error_code, mpi_integer8, mpi_rank
        use input_error_handling, only: fail_input_io
        use ci_restart_units, only: restart_matrix_unit
        use rci_restart_records, only: write_rci_restart_header
        use mpi_io_errors, only: abort_input_mpi

        use posix_services, only: read_random_identity
        integer :: random_source_io_status
        character(512) :: random_source_message
        integer(int64) :: restart_run_id(2)

        ! Stamp every shard from this cold run with the same 128-bit identity.
        if (mpi_rank == 0) then
            call read_random_identity(restart_run_id, random_source_io_status, random_source_message)
            if (random_source_io_status /= 0) call fail_input_io(random_source_io_status, -1, &
                "RCI reading run identity: "//trim(random_source_message), abort_input_mpi)
            if (all(restart_run_id == 0_int64)) call fail_input_io(0, -1, "RCI invalid generated run identity", abort_input_mpi)
        end if
        call mpi_bcast(restart_run_id, size(restart_run_id), mpi_integer8, 0, mpi_comm_world, mpi_error_code)
        call write_rci_restart_header(restart_matrix_unit, abort_input_mpi, restart_run_id)
    end subroutine write_ci_restart_header
end module read_ci_options_interface
