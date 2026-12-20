module read_state_mixing_coefficients_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: read_state_mixing_coefficients
contains

    ! Open the state mixing stream and read the next symmetry block.
    subroutine read_state_mixing_coefficients(state_path_prefix, mixing_file_kind, expected_block_index, input_file, block_rows)
        ! Module dependencies
        use csf_descriptor_reader, only: loaded_csf_basis_id
        use mixing_file_format, only: mixing_file, open_mixing_input, next_mixing_block, read_mixing_levels, read_mixing_vectors
        use calculation_state_files, only: mixing_input_path
        use, intrinsic :: iso_fortran_env, only: output_unit
        use atomic_calculation_state, only: electron_count
        use orbital_csf_basis, only: orbital_count
        use eigenstate_expansions, only: hamiltonian_energy_shift, shifted_eigenvalues, csf_mixing_coefficients
        use selected_level_indices, only: active_level_indices, active_level_count
        use level_symmetry_metadata, only: level_parity_signs, level_two_j_plus_one
        use transition_basis_blocks, only: transition_block_count
        use input_error_handling, only: fail_input_io
        use mpi_state, only: mpi_rank
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: mixing_file_kind
        integer, intent(in) :: expected_block_index
        character(len=*), intent(in) :: state_path_prefix

        integer, intent(out) :: block_rows
        type(mixing_file), intent(inout) :: input_file

        ! Local declarations
        integer :: storage_status
        integer :: stored_block_index, block_two_j_plus_one, block_parity_sign

        if (expected_block_index == 1) then
            call open_mixing_input(input_file, mixing_input_path(state_path_prefix, mixing_file_kind == 0), loaded_csf_basis_id)
            if (electron_count /= input_file%electron_count .or. orbital_count /= input_file%orbital_count .or. &
                transition_block_count /= input_file%block_count) &
                call fail_input_io(0, input_file%unit, "Mixing stream dimensions do not match the biorthogonal basis")
        end if
        if (mpi_rank == 0) write (output_unit, *) "Reading mixing coefficients"
        call next_mixing_block(input_file, stored_block_index, block_rows, active_level_count, block_two_j_plus_one, &
            & block_parity_sign)
        if (stored_block_index /= expected_block_index .or. active_level_count == 0) error stop &
            & "Cannot biorthogonally transform an empty or unordered block"
        allocate(shifted_eigenvalues(active_level_count))
        allocate(csf_mixing_coefficients(block_rows*active_level_count))
        allocate(active_level_indices(active_level_count), stat=storage_status)
        if (storage_status /= 0) error stop "read_state_mixing_coefficients: cannot allocate active_level_indices"
        allocate(level_two_j_plus_one(active_level_count), stat=storage_status)
        if (storage_status /= 0) error stop "read_state_mixing_coefficients: cannot allocate level_two_j_plus_one"
        allocate(level_parity_signs(active_level_count), stat=storage_status)
        if (storage_status /= 0) error stop "read_state_mixing_coefficients: cannot allocate level_parity_signs"
        level_two_j_plus_one(:active_level_count) = block_two_j_plus_one
        level_parity_signs(:active_level_count) = block_parity_sign
        call read_mixing_levels(input_file, active_level_indices, hamiltonian_energy_shift, shifted_eigenvalues)
        call read_mixing_vectors(input_file, csf_mixing_coefficients, block_rows)
        if (mpi_rank == 0) write (output_unit, *) "Finished reading mixing coefficients."
        return
    end subroutine read_state_mixing_coefficients
end module read_state_mixing_coefficients_interface
