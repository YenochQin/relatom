! Exercise process-local SCF state without launching a solver or reading an atomic model.
program scf_state_lifecycle
    use, intrinsic :: iso_fortran_env, only: real64, int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use scf_iteration_state, only: reset_scf_history, release_scf_workspace, first_hamiltonian_solve, first_multiplier_call, &
        previous_damped_orbital, previous_damping_change
    use scf_iteration_state, only: direct_coefficient_capacity, exchange_coefficient_capacity, &
        y_potential_coefficient_capacity, direct_coefficients, exchange_coefficients, y_potential_coefficients, &
        direct_orbital_indices, exchange_coefficient_labels, y_potential_coefficient_labels, &
        direct_coefficient_count, exchange_coefficient_count, y_potential_coefficient_count
    use orbital_csf_basis, only: previous_orbital_energy_changes
    use scf_iteration_state, only: level_average_weights, highest_requested_level_index
    use atomic_calculation_state, only: selected_level_count
    use eigenstate_expansions, only: shifted_eigenvalues, csf_mixing_coefficients
    use orbital_lagrange_multipliers, only: lagrange_multiplier_count, lagrange_orbital_pair_labels, lagrange_multiplier_values
    use block_mean_energies, only: mean_energy_by_block
    use symmetry_block_offsets, only: csf_offsets_by_block, eigenvalue_offsets_by_block, mixing_offsets_by_block, &
        mixing_coefficient_storage_size
    use hamiltonian_symmetry_blocks, only: csf_counts_by_block
    use debug_output_settings, only: rmcdhf_debug_flags, angular_debug_unit
    use atomic_calculation_state, only: working_tolerance
    use atomic_calculation_state, only: requested_level_indices
    use scf_iteration_state, only: requested_level_weights
    use hamiltonian_symmetry_blocks, only: eigenvector_counts_by_block, highest_selected_level_by_block
    use scf_damping_factors, only: mixing_damping_factors
    use eol_level_blocks, only: level_block_indices
    use radial_grid_state, only: radial_point_count, asymptotic_grid_step, transformed_grid_step, radial_grid_scale
    use radial_grid_setup, only: initialize_radial_grid
    use radial_stencil_weights, only: initialize_radial_stencil_weights
    use radial_derivative_stencil, only: derivative_weights
    use radial_wavefunctions, only: allocate_radial_orbital_set, orbitals => current_radial_orbitals
    use radial_quadrature_workspace, only: radial_workspace_a, radial_workspace_b
    use hartree_yz_functions, only: evaluate_hartree_yz_functions, invalidate_hartree_powers
    use radial_ascii_plot, only: plot_radial_orbital_ascii
    implicit none (type, external)

    integer, parameter :: points = 20
    integer :: status, i, pass
    integer(int64) :: cold(2*points), warm(2*points), original(2*points)
    real(real64), parameter :: scales(*) = [0.03_real64, 0.09_real64, 0.03_real64]
    character(160) :: next_line

    ! Exercise a fresh process, A-B-A with different allocations, and idempotent release.
    call release_scf_workspace(.true.)
    allocate(mean_energy_by_block(1),level_average_weights(1))
    call release_scf_workspace(.false.)
    if (associated(mean_energy_by_block) .or. associated(level_average_weights)) error stop "live average weights"
    allocate(csf_counts_by_block(0:2))
    csf_counts_by_block = [0,2,3]
    do pass = 1,3
        call check_scf_run(merge(3,2,pass==2))
    end do
    deallocate(csf_counts_by_block)

    call allocate_radial_orbital_set(orbitals, 1, status)
    if (status /= 0) error stop "test orbital allocation"
    rmcdhf_debug_flags = .false.
    working_tolerance = epsilon(1.0_real64)
    radial_point_count = points
    transformed_grid_step = 0.05_real64
    asymptotic_grid_step = 0.0_real64
    orbitals%last_grid_index(1) = points - 4
    do i = 2, points - 4
        orbitals%large_components(i,1) = 1.0_real64 / real(i, real64)
        orbitals%small_components(i,1) = -0.1_real64 / real(i, real64)
    end do
    do pass = 1, size(scales)
        radial_grid_scale = scales(pass)
        call initialize_radial_grid()
        call initialize_radial_stencil_weights()
        if (derivative_weights(1,2) /= 5748019200.0_real64*(1.0_real64/479001600.0_real64)) &
            error stop "derivative table transposed"
        call sample(warm)
        call invalidate_hartree_powers()
        call sample(cold)
        if (any(warm /= cold)) error stop "Hartree cache survived a grid change"
        if (pass == 1) original = warm
        if (pass == 2 .and. all(warm == original)) error stop "grid change did not exercise cache"
        if (pass == 3 .and. any(warm /= original)) error stop "original grid did not reproduce"
    end do

    ! Fewer than 60 samples must still produce the full 60-row diagnostic twice.
    open(newunit=angular_debug_unit, status="scratch", action="readwrite", form="formatted")
    do pass = 1, 2
        call plot_radial_orbital_ascii(orbitals%large_components(:,1), 1.0_real64, &
            orbitals%small_components(:,1), 1.0_real64, points - 4)
    end do
    rewind(angular_debug_unit)
    block
        character(160) :: first_plot(63)
        do i = 1, size(first_plot)
            read(angular_debug_unit, "(a)") first_plot(i)
        end do
        do i = 1, size(first_plot)
            read(angular_debug_unit, "(a)") next_line
            if (first_plot(i) /= next_line) error stop "radial plot changed on repeated call"
        end do
    end block
    close(angular_debug_unit)
contains
    subroutine check_scf_run(levels)
        integer, intent(in) :: levels

        first_hamiltonian_solve = .false.
        first_multiplier_call = .false.
        previous_orbital_energy_changes = 7
        previous_damped_orbital = 3
        previous_damping_change = -1.0_real64
        selected_level_count = levels
        highest_requested_level_index = levels-1
        allocate(requested_level_indices(levels),requested_level_weights(levels),mixing_damping_factors(levels))
        allocate(eigenvector_counts_by_block(2),highest_selected_level_by_block(2),level_block_indices(levels))
        allocate(level_average_weights(levels),mean_energy_by_block(2))
        allocate(csf_offsets_by_block(2),eigenvalue_offsets_by_block(2),mixing_offsets_by_block(2))
        mixing_coefficient_storage_size = 2+3*(levels-1)
        allocate(shifted_eigenvalues(levels),csf_mixing_coefficients(mixing_coefficient_storage_size))
        requested_level_weights = real(levels,real64)
        mixing_damping_factors = 0.25_real64
        call reset_scf_history()
        if (.not.first_hamiltonian_solve .or. .not.first_multiplier_call) error stop "stale SCF setup"
        if (previous_damped_orbital /= 0 .or. transfer(previous_damping_change,0_int64) /= 0_int64 .or. &
            any(transfer(previous_orbital_energy_changes,[0_int64]) /= 0_int64)) error stop "stale damping"
        if (any(transfer(requested_level_weights,[0_int64]) /= transfer(real(levels,real64),0_int64)) .or. &
            any(transfer(mixing_damping_factors,[0_int64]) /= transfer(0.25_real64,0_int64))) &
            error stop "history reset changed current inputs"

        lagrange_multiplier_count = levels-2
        if (lagrange_multiplier_count > 0) allocate(lagrange_orbital_pair_labels(1),lagrange_multiplier_values(1))
        direct_coefficient_capacity = levels
        exchange_coefficient_capacity = levels
        y_potential_coefficient_capacity = levels
        direct_coefficient_count = 1
        exchange_coefficient_count = 0
        y_potential_coefficient_count = 1
        allocate(direct_coefficients(levels),direct_orbital_indices(levels))
        allocate(exchange_coefficients(levels),exchange_coefficient_labels(levels))
        allocate(y_potential_coefficients(levels),y_potential_coefficient_labels(levels))
        call release_scf_workspace(.true.)
        if (allocated(requested_level_indices) .or. associated(requested_level_weights) .or. &
            associated(mixing_damping_factors) .or. associated(eigenvector_counts_by_block) .or. &
            associated(highest_selected_level_by_block) .or. associated(level_block_indices) .or. &
            associated(level_average_weights)) error stop "live EOL selection"
        if (associated(lagrange_orbital_pair_labels) .or. associated(lagrange_multiplier_values) .or. &
            associated(mean_energy_by_block) .or. associated(csf_offsets_by_block) .or. &
            associated(eigenvalue_offsets_by_block) .or. associated(mixing_offsets_by_block) .or. &
            allocated(shifted_eigenvalues) .or. allocated(csf_mixing_coefficients)) error stop "live block state"
        if (allocated(direct_coefficients) .or. allocated(direct_orbital_indices) .or. &
            allocated(exchange_coefficients) .or. allocated(exchange_coefficient_labels) .or. &
            allocated(y_potential_coefficients) .or. allocated(y_potential_coefficient_labels)) error stop "live potentials"
        if (any([lagrange_multiplier_count,selected_level_count,highest_requested_level_index, &
            mixing_coefficient_storage_size,direct_coefficient_capacity,exchange_coefficient_capacity, &
            y_potential_coefficient_capacity,direct_coefficient_count,exchange_coefficient_count, &
            y_potential_coefficient_count] /= 0)) error stop "stale SCF dimensions"
        call release_scf_workspace(.true.)
        if (.not.associated(csf_counts_by_block)) error stop "released MCP counts"
        if (any(csf_counts_by_block /= [0,2,3])) error stop "changed MCP counts"
    end subroutine

    subroutine sample(bits)
        integer(int64), intent(out) :: bits(2*points)
        call evaluate_hartree_yz_functions(2, 1, 1)
        if (.not.all(ieee_is_finite(radial_workspace_b(:points)))) error stop "nonfinite Hartree result"
        bits = transfer([radial_workspace_a(:points), radial_workspace_b(:points)], bits)
    end subroutine
end program scf_state_lifecycle
