! Exercise the production input paths using a synthetic basis only.
program config_probe
    use iso_fortran_env, only: real64
    use application_config, only: load_config
    use block_level_selection, only: read_block_level_selection
    use solver_dimensions, only: davidson_options
    use hamiltonian_symmetry_blocks, only: symmetry_block_count, csf_counts_by_block, eigenvector_counts_by_block, &
        highest_selected_level_by_block
    use atomic_calculation_state, only: selected_level_count, requested_level_indices
    use orbital_csf_basis, only: orbital_count, orbital_principal_n, orbital_symmetry_labels, max_orbitals
    use scf_config, only: scf_selection, scf_overrides
    use read_eol_level_weights_interface, only: read_eol_level_weights
    use scf_iteration_state, only: radial_solution_methods, maximum_scf_iterations, orbital_updates_per_scf_iteration
    use fixed_orbital_flags, only: is_orbital_fixed
    use scf_damping_factors, only: orbital_damping_factors, mixing_damping_factors
    use scf_orthogonality_control, only: enforce_orbital_orthogonality
    use radial_node_count_settings, only: relative_extremum_cutoff
    use scf_policy, only: choice_length, policy_defaults, read_scf_settings, stopping_mode, &
        correlation_phase, resolve_default_phase, read_orthogonalization_order
    use radial_config, only: apply_grid
    use radial_grid_state, only: radial_point_count, radial_grid_scale, transformed_grid_step, asymptotic_grid_step
    implicit none (type,external)
    type(davidson_options) :: options
    character(choice_length) :: choices(size(policy_defaults))
    integer :: indices(max_orbitals), n
    logical :: defaults, sort_by_error
    real(real64) :: weights(4)

    call load_config("mcdhf")
    call read_scf_settings(defaults,choices)
    if (defaults .or. stopping_mode/="joint2" .or. choices(6)/="" .or. &
        choices(3)/="4") error stop "SCF policy"
    symmetry_block_count = 2
    allocate(csf_counts_by_block(3),eigenvector_counts_by_block(2),highest_selected_level_by_block(2))
    csf_counts_by_block = [8,4,0]
    call read_block_level_selection([character(8) :: "0+","1+"],options,.true.)
    if (selected_level_count/=4 .or. any(requested_level_indices/=[1,2,5,2])) error stop "root order"
    if (any(highest_selected_level_by_block/=[5,2])) error stop "highest roots"
    call read_eol_level_weights(selected_level_count,weights)
    if (any(abs(weights-[1,2,4,1]/8.0_real64)>0.0_real64)) error stop "EOL normalization"

    orbital_count = 3
    orbital_principal_n(:3) = 4
    orbital_symmetry_labels(:3) = ["s ","p-","p "]
    call scf_selection("varied_orbitals",indices,n)
    if (n/=3 .or. any(indices(:3)/=[3,1,2])) error stop "update order"
    call scf_selection("spectroscopic_orbitals",indices,n)
    if (n/=1 .or. indices(1)/=1) error stop "spectroscopic"
    is_orbital_fixed(:3) = .false.
    radial_solution_methods(:3) = [1,3,3]
    orbital_updates_per_scf_iteration = 4
    relative_extremum_cutoff = 0.05_real64
    orbital_damping_factors(:3) = 0.0_real64
    allocate(mixing_damping_factors(4))
    call scf_overrides()
    if (maximum_scf_iterations/=100 .or. any(radial_solution_methods(:3)/=[2,4,3])) error stop "SCF overrides"
    if (any(abs(orbital_damping_factors(:3)-[-0.5_real64,0.0_real64,0.0_real64])>0.0_real64)) error stop "damping"
    if (abs(mixing_damping_factors(3)-0.3_real64)>0.0_real64) error stop "mix damping"
    call resolve_default_phase(choices(6),.true.,enforce_orbital_orthogonality)
    call read_orthogonalization_order(sort_by_error)
    if (correlation_phase/="origin" .or. .not.sort_by_error) error stop "orthogonalization"
    radial_grid_scale = 1.0_real64
    transformed_grid_step = 0.05_real64
    asymptotic_grid_step = 0.0_real64
    radial_point_count = 100
    call apply_grid()
    if (abs(transformed_grid_step-0.03125_real64)>0.0_real64 .or. radial_point_count/=100) error stop "grid"
end program config_probe
