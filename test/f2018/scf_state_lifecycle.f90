! Exercise process-local SCF state without launching a solver or reading an atomic model.
program scf_state_lifecycle
    use, intrinsic :: iso_fortran_env, only: real64, int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use scf_iteration_state, only: reset_scf_history, release_eol_selection, first_hamiltonian_solve, first_multiplier_call, &
        previous_damped_orbital, previous_damping_change
    use debug_output_settings, only: rmcdhf_debug_flags, angular_debug_unit
    use atomic_calculation_state, only: working_tolerance
    use atomic_calculation_state, only: requested_level_indices, requested_level_weights
    use hamiltonian_symmetry_blocks, only: eigenvector_counts_by_block, highest_selected_level_by_block
    use scf_damping_factors, only: mixing_damping_factors
    use transition_block_indices, only: level_block_indices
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

    first_hamiltonian_solve = .false.
    first_multiplier_call = .false.
    previous_damped_orbital = 3
    previous_damping_change = -1.0_real64
    call reset_scf_history()
    if (.not.first_hamiltonian_solve .or. .not.first_multiplier_call) error stop "stale SCF setup"
    if (previous_damped_orbital /= 0 .or. previous_damping_change /= 0.0_real64) error stop "stale MPI damping"

    do pass = 1,2
        allocate(requested_level_indices(pass),requested_level_weights(pass),mixing_damping_factors(pass))
        allocate(eigenvector_counts_by_block(1),highest_selected_level_by_block(1),level_block_indices(pass))
        call release_eol_selection()
        if (allocated(requested_level_indices) .or. associated(requested_level_weights) .or. &
            associated(mixing_damping_factors) .or. associated(eigenvector_counts_by_block) .or. &
            associated(highest_selected_level_by_block) .or. associated(level_block_indices)) error stop "live EOL selection"
    end do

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
    subroutine sample(bits)
        integer(int64), intent(out) :: bits(2*points)
        call evaluate_hartree_yz_functions(2, 1, 1)
        if (.not.all(ieee_is_finite(radial_workspace_b(:points)))) error stop "nonfinite Hartree result"
        bits = transfer([radial_workspace_a(:points), radial_workspace_b(:points)], bits)
    end subroutine
end program scf_state_lifecycle
