! Read and distribute the radial, orbital, and level options for the MPI SCF calculation.
module read_scf_options_mpi_interface
    use application_config, only: cfg_real
    use scf_config, only: scf_overrides
    use radial_config, only: apply_grid
    implicit none (type, external)

    ! Module interface
    private
    public :: read_scf_options_mpi
contains

    subroutine read_scf_options_mpi(extended_optimal_level, block_labels, nucleus_file_path, radial_file_path, options)
        ! Module dependencies
        use solver_dimensions, only: davidson_options
        use, intrinsic :: iso_fortran_env, only: real64
        use grasp_parameters,    only: max_radial_points
        use radial_node_count_settings, only: relative_extremum_cutoff
        use scf_damping_factors, only: orbital_damping_factors
        use relativistic_parameters, only: initialize_relativity
        use mpi_relativity, only: verify_relativity
        use atomic_calculation_state, only: working_tolerance, nuclear_charge
        use physical_constants, only: vacuum_speed_of_light_au
        use radial_grid_state, only: transformed_grid_step, asymptotic_grid_step, radial_point_count, radial_grid_scale
        use orbital_inversion_flags, only: suppress_radial_inversion
        use angular_solver_input, only: mcp_diagonal_only
        use expected_orbital_nodes, only: expected_radial_node_counts
        use nuclear_model_parameters_state, only: nuclear_model_parameter_count
        use orbital_csf_basis, only: orbital_kappa, orbital_principal_n, orbital_count
        use scf_iteration_state, only: orbital_self_consistency_errors, radial_solution_methods
        use mpi_nucleus_input, only: read_mpi_nucleus_data
        use radial_stencil_weights, only: initialize_radial_stencil_weights
        use radial_operations, only: initialize_radial_grid
        use scf_factor_config, only: scf_factor_limit
        use scf_radial_factors, only: prepare_scf_factors
        use mpi_radial_grid_factors, only: agree_radial_capacity
        use radial_operations, only: calculate_nuclear_coulomb_potential
        use mpi_radial_wavefunction_file, only: read_mpi_radial_wavefunction_file

        ! Procedure interfaces
        use read_eol_average_options_mpi_interface, only: read_eol_average_options_mpi

        ! Module dependencies
        implicit none (type, external)

        ! Arguments
        type(davidson_options), intent(in) :: options
        logical, intent(out) :: extended_optimal_level
        character  :: nucleus_file_path*(*)
        character  :: radial_file_path*(*)
        character  :: block_labels(*)*8

        ! Read the nuclear parameters from nucleus.nml.
        call read_mpi_nucleus_data (nucleus_file_path)
        ! Set default speed of light and grid parameters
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
        call initialize_relativity(cfg_real("speed_of_light_au",vacuum_speed_of_light_au))
        call verify_relativity()
        working_tolerance = cfg_real("working_tolerance",transformed_grid_step**6)
        ! Initialize the radial integration and derivative stencils.
        call initialize_radial_stencil_weights
        ! Build the radial grid and its derivative arrays.
        call initialize_radial_grid
        ! Tabulate the nuclear Coulomb potential multiplied by -r.
        call calculate_nuclear_coulomb_potential
        if (scf_factor_limit > 0) call prepare_scf_factors(scf_factor_limit,agree_radial_capacity)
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

        if (mcp_diagonal_only()) error stop &
            "Each symmetry block requires an atomic state function. Regenerate the angular data with spin-angular."
        extended_optimal_level = .true.
        call read_eol_average_options_mpi (block_labels,options)
        call scf_overrides()
    end subroutine read_scf_options_mpi
end module read_scf_options_mpi_interface
