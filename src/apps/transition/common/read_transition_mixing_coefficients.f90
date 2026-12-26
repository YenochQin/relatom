module read_transition_mixing_coefficients_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: open_transition_mixing_pair, read_transition_mixing_coefficients
contains

    subroutine open_transition_mixing_pair(initial, final, paths, basis_ids, same_state)
        use calculation_state_files, only: state_files
        use mixing_file_format, only: mixing_file, open_mixing_input
        implicit none (type, external)
        type(mixing_file), intent(out) :: initial, final
        type(state_files), intent(in) :: paths(2)
        character(*), intent(in) :: basis_ids(2)
        logical, intent(in) :: same_state

        call open_mixing_input(initial, paths(1)%mixing, basis_ids(1))
        if (same_state) then
            ! Independent block cursors use positional reads on the same connected unit.
            final = initial
        else
            call open_mixing_input(final, paths(2)%mixing, basis_ids(2))
        end if
    end subroutine open_transition_mixing_pair

    ! Advance one stream cursor and fill the chosen side's level arrays and level-major CI vectors.
    subroutine read_transition_mixing_coefficients(input_file, basis_side_code)
        ! Module dependencies
        use mixing_file_format, only: mixing_file, next_mixing_block, read_mixing_levels, read_mixing_vectors
        use biorthogonal_orbital_sets, only: final_csf_count, initial_csf_count
        use eigenstate_expansions, only: final_hamiltonian_energy_shift, initial_hamiltonian_energy_shift, &
            final_shifted_eigenvalues, initial_shifted_eigenvalues, &
            final_csf_mixing_coefficients, initial_csf_mixing_coefficients
        use selected_level_indices, only: final_level_indices, initial_level_indices, final_level_count, initial_level_count
        use level_symmetry_metadata, only: final_level_parity_signs, initial_level_parity_signs, final_level_two_j_plus_one, &
            initial_level_two_j_plus_one
        implicit none (type, external)

        ! Arguments
        type(mixing_file), intent(inout) :: input_file
        integer , intent(in) :: basis_side_code

        ! Local declarations
        integer :: storage_status
        integer :: mixing_block_index, block_two_j_plus_one, block_parity_sign

        if (basis_side_code == 1) then
            call next_mixing_block(input_file, mixing_block_index, initial_csf_count, initial_level_count, &
                block_two_j_plus_one, block_parity_sign)
            allocate(initial_shifted_eigenvalues(initial_level_count), stat=storage_status)
            if (storage_status /= 0) error stop "read_transition_mixing_coefficients: cannot allocate initial_shifted_eigenvalues"
            allocate(initial_csf_mixing_coefficients(initial_csf_count*initial_level_count), stat=storage_status)
            if (storage_status /= 0) &
                error stop "read_transition_mixing_coefficients: cannot allocate initial_csf_mixing_coefficients"
            allocate(initial_level_indices(initial_level_count), stat=storage_status)
            if (storage_status /= 0) error stop "read_transition_mixing_coefficients: cannot allocate initial_level_indices"
            allocate(initial_level_two_j_plus_one(initial_level_count), stat=storage_status)
            if (storage_status /= 0) error stop "read_transition_mixing_coefficients: cannot allocate initial_level_two_j_plus_one"
            allocate(initial_level_parity_signs(initial_level_count), stat=storage_status)
            if (storage_status /= 0) error stop "read_transition_mixing_coefficients: cannot allocate initial_level_parity_signs"
            initial_level_two_j_plus_one(:initial_level_count) = block_two_j_plus_one
            initial_level_parity_signs(:initial_level_count) = block_parity_sign
            call read_mixing_levels(input_file, initial_level_indices, initial_hamiltonian_energy_shift, &
                initial_shifted_eigenvalues)
            call read_mixing_vectors(input_file, initial_csf_mixing_coefficients, initial_csf_count)

        else

            call next_mixing_block(input_file, mixing_block_index, final_csf_count, final_level_count, block_two_j_plus_one, &
                block_parity_sign)
            allocate(final_shifted_eigenvalues(final_level_count), stat=storage_status)
            if (storage_status /= 0) error stop "read_transition_mixing_coefficients: cannot allocate final_shifted_eigenvalues"
            allocate(final_csf_mixing_coefficients(final_csf_count*final_level_count), stat=storage_status)
            if (storage_status /= 0) error stop "read_transition_mixing_coefficients: cannot allocate final_csf_mixing_coefficients"
            allocate(final_level_indices(final_level_count), stat=storage_status)
            if (storage_status /= 0) error stop "read_transition_mixing_coefficients: cannot allocate final_level_indices"
            allocate(final_level_two_j_plus_one(final_level_count), stat=storage_status)
            if (storage_status /= 0) error stop "read_transition_mixing_coefficients: cannot allocate final_level_two_j_plus_one"
            allocate(final_level_parity_signs(final_level_count), stat=storage_status)
            if (storage_status /= 0) error stop "read_transition_mixing_coefficients: cannot allocate final_level_parity_signs"
            final_level_two_j_plus_one(:final_level_count) = block_two_j_plus_one
            final_level_parity_signs(:final_level_count) = block_parity_sign
            call read_mixing_levels(input_file, final_level_indices, final_hamiltonian_energy_shift, &
                final_shifted_eigenvalues)
            call read_mixing_vectors(input_file, final_csf_mixing_coefficients, final_csf_count)
        end if

        return
    end subroutine read_transition_mixing_coefficients
end module read_transition_mixing_coefficients_interface
