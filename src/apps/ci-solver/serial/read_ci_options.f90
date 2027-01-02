! Set up the nuclear and radial data and choose the interactions included in the CI Hamiltonian.
module read_ci_options_interface
    use ci_config, only: apply_ci_corrections
    use application_config, only: cfg_real, config_error, cfg_flag
    implicit none (type, external)

    ! Module interface
    private
    public :: read_ci_options, write_ci_restart_header
contains

    subroutine read_ci_options (nucleus_file_path, radial_file_path)
        use iso_fortran_env, only: real64
        ! Module dependencies
        use rci_csf_block_reader, only: read_csf_zero_order_counts
        use grasp_parameters,   only: max_radial_points
        use first_order_csf_cutoffs, only: use_first_order_csf_perturbation
        use relativistic_parameters, only: initialize_relativity
        use atomic_calculation_state, only: nuclear_charge, working_tolerance
        use physical_constants, only: vacuum_speed_of_light_au
        use radial_grid_state, only: radial_point_count, &
            radial_grid_scale, transformed_grid_step, asymptotic_grid_step
        use hamiltonian_symmetry_blocks, only: csf_counts_by_block, symmetry_block_count
        use rci_csf_cutoffs, only: csf_cutoff_by_block
        use radial_operations, only: calculate_nuclear_coulomb_potential
        use radial_operations, only: initialize_radial_grid
        use nucleus_data_input, only: read_nucleus_data
        use radial_stencil_weights, only: initialize_radial_stencil_weights
        use radial_wavefunction_input, only: read_radial_wavefunction_file
        implicit none (type, external)

        ! Arguments
        character(len=*) :: nucleus_file_path, radial_file_path

        ! Local declarations
        integer :: input_status
        ! Load the nuclear and isotope parameters for the CI Hamiltonian.
        call read_nucleus_data (nucleus_file_path)
        ! Allow the default speed of light to be overridden for this calculation.
        call initialize_relativity(cfg_real("speed_of_light_au",vacuum_speed_of_light_au))
        ! Select any first-order partition of the CSF basis.
        use_first_order_csf_perturbation = cfg_flag("zero_first")

        if (use_first_order_csf_perturbation) then
            call read_csf_zero_order_counts(csf_cutoff_by_block,input_status)
            if (input_status/=0) call config_error("zero_first","invalid descriptor partition")
        else
            csf_cutoff_by_block = csf_counts_by_block(1:symmetry_block_count)
        end if

        ! Select the Breit interaction and optional frequency scaling.
        call apply_ci_corrections()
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
        use ci_restart_units, only: restart_matrix_unit
        use rci_restart_records, only: write_rci_restart_header

        call write_rci_restart_header(restart_matrix_unit)
    end subroutine write_ci_restart_header
end module read_ci_options_interface
