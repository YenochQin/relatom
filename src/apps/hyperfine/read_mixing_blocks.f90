! Load level energies and mixing coefficients from the selected block-structured mixing file.
module read_mixing_blocks_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: read_mixing_blocks
contains

    subroutine read_mixing_blocks(state_name, mixing_file_kind)
        ! Module dependencies
        use mixing_file_format, only: mixing_file, open_mixing_input, next_mixing_block, &
            read_mixing_levels, assemble_mixing_block
        use csf_descriptor_reader, only: loaded_csf_basis_id
        use csf_quantum_queries, only: csf_parity_code, csf_total_j_code
        use input_error_handling, only: fail_input_io
        use transition_basis_blocks, only: transition_block_count, cumulative_csf_counts
        use, intrinsic :: iso_fortran_env, only: output_unit
        use, intrinsic :: iso_fortran_env, only: real64
        use calculation_state_files, only: mixing_input_path
        use atomic_calculation_state, only: electron_count
        use eigenstate_expansions, only: hamiltonian_energy_shift, shifted_eigenvalues, csf_mixing_coefficients
        use orbital_csf_basis, only: csf_count, orbital_count
        use selected_level_indices, only: active_level_indices, active_level_count
        use level_symmetry_metadata, only: level_parity_signs, level_two_j_plus_one
        implicit none (type, external)
        integer :: storage_status

        ! Arguments and local declarations
        integer, intent(in)           :: mixing_file_kind
        character(*), intent(in) :: state_name
        integer :: total_csf_count, total_level_count, block_count, &
                & preceding_level_count, &
            preceding_csf_count, preceding_coefficient_count, contributing_csf_count, block_index, stored_block_index, &
                & block_csf_count, block_level_count, block_two_j_plus_one, block_parity_sign
        real(real64) :: weighted_energy_shift_sum
        character :: mixing_file_path*256
        type(mixing_file) :: mixing_input
        logical, allocatable :: root_seen(:)
        integer :: flattened_level_index, root_index

        mixing_file_path = mixing_input_path(state_name, mixing_file_kind == 0)
        call open_mixing_input(mixing_input, mixing_file_path, loaded_csf_basis_id)
        if (mixing_input%electron_count /= electron_count .or. mixing_input%orbital_count /= orbital_count .or. &
            mixing_input%csf_count /= csf_count .or. mixing_input%block_count /= transition_block_count) &
            call fail_input_io(0, mixing_input%unit, "Mixing dimensions do not match the loaded CSF basis")
        total_csf_count = mixing_input%csf_count
        total_level_count = mixing_input%level_count
        block_count = mixing_input%block_count
        write (output_unit, *) "  electron_count = ", electron_count
        write (output_unit, *) "  total_csf_count = ", total_csf_count
        write (output_unit, *) "  orbital_count = ", orbital_count
        write (output_unit, *) "  block_count = ", block_count
        write (output_unit, *)

        ! Allocate the assembled level arrays and mixing vectors.

        allocate(shifted_eigenvalues(total_level_count))
        allocate(csf_mixing_coefficients(total_csf_count*total_level_count))
        allocate(active_level_indices(total_level_count), stat=storage_status)
        if (storage_status /= 0) error stop "read_mixing_blocks: cannot allocate active_level_indices"
        allocate(level_two_j_plus_one(total_level_count), stat=storage_status)
        if (storage_status /= 0) error stop "read_mixing_blocks: cannot allocate level_two_j_plus_one"
        allocate(level_parity_signs(total_level_count), stat=storage_status)
        if (storage_status /= 0) error stop "read_mixing_blocks: cannot allocate level_parity_signs"

        ! Initialize mixing coefficients to zero; others are fine
        csf_mixing_coefficients(:total_level_count*total_csf_count) = 0.0_real64

        ! Track the offsets of completed blocks and the CSF-weighted energy sum.

        preceding_level_count = 0
        preceding_csf_count = 0
        preceding_coefficient_count = 0
        contributing_csf_count = 0
        weighted_energy_shift_sum = 0.0_real64

        write (output_unit, '(A)') "Mixing file blocks (configuration state functions, levels, angular degeneracy and parity)"
        write (output_unit, '(5(1X,A))') "stored_block_index", "block_csf_count", "block_level_count", &
            "block_two_j_plus_one", "block_parity_sign"
        do block_index = 1, block_count

            call next_mixing_block(mixing_input, stored_block_index, block_csf_count, block_level_count, &
                block_two_j_plus_one, block_parity_sign)
            write (output_unit, "(1X,I18,1X,I15,1X,I17,1X,I20,1X,I17)") stored_block_index, block_csf_count, block_level_count, &
                block_two_j_plus_one, block_parity_sign
            if (block_index /= stored_block_index .or. block_csf_count /= cumulative_csf_counts(block_index)-preceding_csf_count) &
                call fail_input_io(0, mixing_input%unit, "Mixing block does not match the CSF partition")
            if (block_two_j_plus_one /= csf_total_j_code(preceding_csf_count+1) .or. &
                block_parity_sign /= csf_parity_code(preceding_csf_count+1)) &
                call fail_input_io(0, mixing_input%unit, "Mixing block J or parity does not match the CSF basis")

            if (block_level_count > 0) then

                call read_mixing_levels(mixing_input, &
                    active_level_indices(preceding_level_count+1:preceding_level_count+block_level_count), &
                    hamiltonian_energy_shift, shifted_eigenvalues(preceding_level_count+1:preceding_level_count+block_level_count))
                if (block_level_count > 1) then
                    allocate(root_seen(block_csf_count), source=.false.)
                    do flattened_level_index = preceding_level_count+1, preceding_level_count+block_level_count
                        root_index = active_level_indices(flattened_level_index)
                        if (root_seen(root_index)) call fail_input_io(0, mixing_input%unit, "Duplicate ASF root in mixing block")
                        root_seen(root_index) = .true.
                    end do
                    deallocate(root_seen)
                end if
                call assemble_mixing_block(mixing_input, &
                    shifted_eigenvalues(preceding_level_count+1:preceding_level_count+block_level_count), &
                    level_two_j_plus_one(preceding_level_count+1:preceding_level_count+block_level_count), &
                    level_parity_signs(preceding_level_count+1:preceding_level_count+block_level_count), &
                    csf_mixing_coefficients(preceding_coefficient_count+preceding_csf_count+1:), total_csf_count, &
                    block_two_j_plus_one, block_parity_sign, hamiltonian_energy_shift, &
                    weighted_energy_shift_sum, contributing_csf_count)
            end if

            preceding_level_count = preceding_level_count + block_level_count
            preceding_csf_count = preceding_csf_count + block_csf_count
            preceding_coefficient_count = preceding_coefficient_count + block_level_count*total_csf_count

        end do

        ! Average the block energy shifts weighted by the CSF counts of the blocks containing eigenstates.

        hamiltonian_energy_shift = weighted_energy_shift_sum/contributing_csf_count

        if (total_csf_count /= contributing_csf_count) write (output_unit, *) &
            "The average energy includes only symmetry blocks with computed eigenstates."

        ! Express the level energies relative to the common shift.
        shifted_eigenvalues(:total_level_count) = shifted_eigenvalues(:total_level_count) - hamiltonian_energy_shift

        close(mixing_input%unit)

        active_level_count = total_level_count

        return
    end subroutine read_mixing_blocks
end module read_mixing_blocks_interface
