module scf_iteration_state
    ! Module dependencies
    use, intrinsic :: iso_fortran_env, only: real64
    use grasp_parameters,    only: max_orbitals
    implicit none (type, external)

    ! Module interface
    private :: real64

    ! The initial Hamiltonian solve and Davidson basis selection are independent.
    logical :: first_hamiltonian_solve = .true., first_multiplier_call = .true.
    integer :: previous_damped_orbital = 0
    real(real64) :: previous_damping_change = 0.0_real64

    ! Only method 3 on a varied correlation orbital participates in the optional guard.
    type :: radial_update_history
        integer :: small_norm_count = 0, growth_count = 0
        real(real64) :: previous_oscillation = 0.0_real64
        logical :: prefer_variation = .false.
    end type radial_update_history
    type(radial_update_history) :: radial_history(max_orbitals)

    ! Module state
    real(real64) :: orbital_occupation_weights(max_orbitals)
    integer :: radial_solution_methods(max_orbitals)
    real(real64) :: orbital_self_consistency_errors(max_orbitals)
    real(real64) :: lower_trial_energy_bound, upper_trial_energy_bound, initial_lower_trial_energy_bound, &
        initial_upper_trial_energy_bound, asymptotic_nuclear_charge
    integer :: direct_coefficient_count, exchange_coefficient_count, y_potential_coefficient_count, &
        direct_coefficient_capacity, exchange_coefficient_capacity, y_potential_coefficient_capacity
    real(real64), allocatable :: direct_coefficients(:), exchange_coefficients(:), y_potential_coefficients(:)
    integer, allocatable :: direct_orbital_indices(:), exchange_coefficient_labels(:), y_potential_coefficient_labels(:)
contains
    subroutine reset_scf_history()
        use orbital_csf_basis, only: previous_orbital_energy_changes

        radial_history = radial_update_history()
        previous_orbital_energy_changes = 0.0_real64
        first_hamiltonian_solve = .true.
        first_multiplier_call = .true.
        previous_damped_orbital = 0
        previous_damping_change = 0.0_real64
    end subroutine

    ! Release the selection owned by one completed EOL calculation. The
    ! sentinel-bearing CSF count table belongs to the MCP input, not the selection.
    subroutine release_eol_selection()
        use atomic_calculation_state, only: requested_level_indices, requested_level_weights, &
            selected_level_count, highest_requested_level_index
        use hamiltonian_symmetry_blocks, only: eigenvector_counts_by_block, highest_selected_level_by_block
        use scf_damping_factors, only: mixing_damping_factors
        use transition_block_indices, only: level_block_indices

        if (allocated(requested_level_indices)) deallocate(requested_level_indices)
        if (associated(requested_level_weights)) deallocate(requested_level_weights)
        if (associated(mixing_damping_factors)) deallocate(mixing_damping_factors)
        if (associated(eigenvector_counts_by_block)) deallocate(eigenvector_counts_by_block)
        if (associated(highest_selected_level_by_block)) deallocate(highest_selected_level_by_block)
        if (associated(level_block_indices)) deallocate(level_block_indices)
        selected_level_count = 0
        highest_requested_level_index = 0
    end subroutine release_eol_selection

    ! End one SCF run. Allocation, not the number of active entries in the
    ! last iteration, determines ownership. The caller owns the CSF data.
    subroutine release_scf_workspace(extended_optimal_level)
        use atomic_calculation_state, only: level_average_weights
        use eigenstate_expansions, only: shifted_eigenvalues, csf_mixing_coefficients
        use orbital_lagrange_multipliers, only: lagrange_multiplier_values, lagrange_orbital_pair_labels, &
            lagrange_multiplier_count
        use block_mean_energies, only: mean_energy_by_block
        use symmetry_block_offsets, only: csf_offsets_by_block, eigenvalue_offsets_by_block, mixing_offsets_by_block, &
            mixing_coefficient_storage_size
        logical, intent(in) :: extended_optimal_level

        if (associated(level_average_weights)) deallocate(level_average_weights)
        if (associated(lagrange_orbital_pair_labels)) deallocate(lagrange_orbital_pair_labels)
        if (associated(lagrange_multiplier_values)) deallocate(lagrange_multiplier_values)
        lagrange_multiplier_count = 0

        if (allocated(direct_coefficients)) deallocate(direct_coefficients)
        if (allocated(direct_orbital_indices)) deallocate(direct_orbital_indices)
        if (allocated(exchange_coefficients)) deallocate(exchange_coefficients)
        if (allocated(exchange_coefficient_labels)) deallocate(exchange_coefficient_labels)
        if (allocated(y_potential_coefficients)) deallocate(y_potential_coefficients)
        if (allocated(y_potential_coefficient_labels)) deallocate(y_potential_coefficient_labels)
        direct_coefficient_capacity = 0
        exchange_coefficient_capacity = 0
        y_potential_coefficient_capacity = 0
        direct_coefficient_count = 0
        exchange_coefficient_count = 0
        y_potential_coefficient_count = 0

        if (extended_optimal_level) then
            if (allocated(shifted_eigenvalues)) deallocate(shifted_eigenvalues)
            if (allocated(csf_mixing_coefficients)) deallocate(csf_mixing_coefficients)
            call release_eol_selection()
        end if
        if (associated(mean_energy_by_block)) deallocate(mean_energy_by_block)
        if (associated(csf_offsets_by_block)) deallocate(csf_offsets_by_block)
        if (associated(eigenvalue_offsets_by_block)) deallocate(eigenvalue_offsets_by_block)
        if (associated(mixing_offsets_by_block)) deallocate(mixing_offsets_by_block)
        mixing_coefficient_storage_size = 0
    end subroutine release_scf_workspace

    subroutine reserve_potential_coefficients(labels, coefficients, capacity, required)
        integer, allocatable, intent(inout) :: labels(:)
        real(real64), allocatable, intent(inout) :: coefficients(:)
        integer, intent(inout) :: capacity
        integer, intent(in) :: required
        integer :: new_capacity
        integer, allocatable :: new_labels(:)
        real(real64), allocatable :: new_coefficients(:)

        if (required <= capacity) return
        if (capacity > huge(capacity)-capacity) error stop "SCF coefficient capacity overflow"
        new_capacity = max(64, 2*capacity, required)
        allocate(new_labels(new_capacity), new_coefficients(new_capacity))
        ! A request comes when the next coefficient would exceed the current table.
        if (capacity > 0) then
            new_labels(:capacity) = labels(:capacity)
            new_coefficients(:capacity) = coefficients(:capacity)
        end if
        call move_alloc(new_labels, labels)
        call move_alloc(new_coefficients, coefficients)
        capacity = new_capacity
    end subroutine reserve_potential_coefficients
end module scf_iteration_state
