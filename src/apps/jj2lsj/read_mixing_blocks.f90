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
        use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
        use, intrinsic :: iso_fortran_env, only: real64, int64
        use calculation_state_files, only: mixing_input_path
        use atomic_calculation_state, only: electron_count
        use eigenstate_expansions, only: hamiltonian_energy_shift, shifted_eigenvalues, csf_mixing_coefficients
        use orbital_csf_basis, only: csf_count, orbital_count
        use csf_quantum_queries, only: csf_total_j_code, csf_parity_code
        use selected_level_indices, only: active_level_indices, active_level_count
        use level_symmetry_metadata, only: level_parity_signs, level_two_j_plus_one
        use transition_basis_blocks,            only: transition_level_counts_by_block, transition_csf_counts_by_block, &
            transition_two_j_by_block, transition_block_count, cumulative_csf_counts
        implicit none (type, external)

        ! Arguments and local declarations
        integer :: mix_electron_count, mix_orbital_count
        integer , intent(in) :: mixing_file_kind
        character(*), intent(in) :: state_name
        integer :: total_csf_count, block_count, expected_block_index, block_index
        integer :: block_csf_count, block_level_count, two_j_plus_one, parity_sign
        integer :: total_level_count, preceding_level_count, preceding_csf_count, energy_shift_csf_count
        real(real64) :: csf_weighted_energy_shift
        integer(int64) :: preceding_mixing_value_count, mixing_vector_stride
        character(len=256) :: mixing_file_path
        type(mixing_file) :: input_file

        mixing_file_path = mixing_input_path(state_name, mixing_file_kind == 0)
        call open_mixing_input(input_file, mixing_file_path, loaded_csf_basis_id)
        mix_electron_count = input_file%electron_count
        mix_orbital_count = input_file%orbital_count
        total_csf_count = input_file%csf_count
        total_level_count = input_file%level_count
        block_count = input_file%block_count

        if (mix_electron_count /= electron_count .or. total_csf_count /= csf_count .or. &
            mix_orbital_count < orbital_count .or. block_count /= transition_block_count) then
            error stop "JJ2LSJ mixing header does not match descriptor basis"
        end if
        if (total_level_count < 1 .or. total_level_count > csf_count) error stop "JJ2LSJ invalid mixing level count"
        write (output_unit, "(A,I0)") &
            "  electron_count = ", electron_count, &
            "  total_csf_count = ", total_csf_count, &
            "  mix_orbital_count = ", mix_orbital_count, &
            "  block_count = ", block_count
        mixing_vector_stride = total_csf_count

        ! Allocate the flattened level and CSF arrays used by LSJ conversion.

        allocate (shifted_eigenvalues(total_level_count))
        allocate (csf_mixing_coefficients(mixing_vector_stride*total_level_count))
        allocate (active_level_indices(total_level_count))
        allocate (level_two_j_plus_one(total_level_count))
        allocate (level_parity_signs(total_level_count))

        ! Initialize mixing coefficients to zero; others are fine
        csf_mixing_coefficients(:total_level_count*mixing_vector_stride) = 0.0_real64

        ! Track preceding levels, CSFs and vector entries, and accumulate the block energy origins.

        preceding_level_count = 0
        preceding_csf_count = 0
        preceding_mixing_value_count = 0
        energy_shift_csf_count = 0
        csf_weighted_energy_shift = 0.0_real64

        write (output_unit, "(/,A11,1X,A15,1X,A17,1X,A14,1X,A11)") &
            "block_index", "block_csf_count", "block_level_count", "two_j_plus_one", "parity_sign"
        do expected_block_index = 1, block_count

            call next_mixing_block(input_file, block_index, block_csf_count, block_level_count, two_j_plus_one, parity_sign)
            write (output_unit, "(I11,1X,I15,1X,I17,1X,I14,1X,I11)") &
                block_index, block_csf_count, block_level_count, two_j_plus_one, parity_sign
            if (expected_block_index /= block_index .or. &
                block_csf_count /= cumulative_csf_counts(expected_block_index) - preceding_csf_count) then
                error stop "JJ2LSJ mixing block does not match descriptor CSF partition"
            end if
            if (block_level_count < 0 .or. block_level_count > block_csf_count .or. block_level_count > total_level_count - &
                preceding_level_count) then
                error stop "JJ2LSJ invalid mixing block level count"
            end if
            if (block_level_count > 0) then
                if (two_j_plus_one /= csf_total_j_code(preceding_csf_count+1) .or. &
                    parity_sign /= csf_parity_code(preceding_csf_count+1)) then
                    error stop "JJ2LSJ mixing block does not match descriptor symmetry"
                end if
            end if
            transition_level_counts_by_block(block_index) = block_level_count
            transition_csf_counts_by_block(block_index) = block_csf_count
            transition_two_j_by_block(block_index) = two_j_plus_one - 1

            if (block_level_count > 0) then

                call read_mixing_levels(input_file, active_level_indices(preceding_level_count+1:preceding_level_count+ &
                    block_level_count), &
                    hamiltonian_energy_shift, shifted_eigenvalues(preceding_level_count+1:preceding_level_count+block_level_count))
                call assemble_mixing_block(input_file, shifted_eigenvalues(preceding_level_count+1:preceding_level_count+ &
                    block_level_count), &
                    level_two_j_plus_one(preceding_level_count+1:preceding_level_count+block_level_count), &
                    level_parity_signs(preceding_level_count+1:preceding_level_count+block_level_count), &
                    csf_mixing_coefficients(preceding_mixing_value_count+preceding_csf_count+1:), total_csf_count, &
                    two_j_plus_one, parity_sign, hamiltonian_energy_shift, csf_weighted_energy_shift, energy_shift_csf_count)
            end if
            preceding_level_count = preceding_level_count + block_level_count
            preceding_csf_count = preceding_csf_count + block_csf_count
            preceding_mixing_value_count = preceding_mixing_value_count + block_level_count*mixing_vector_stride
        end do

        ! Weight the energy origin by CSF counts only for blocks with a computed level.

        if (preceding_level_count /= total_level_count) error stop "JJ2LSJ mixing blocks disagree with total level count"
        hamiltonian_energy_shift = csf_weighted_energy_shift/energy_shift_csf_count

        if (total_csf_count /= energy_shift_csf_count) write (error_unit, *) &
            "Not all blocks are diagonalized --- Average E ", "not correct"

        ! Express all retained energies relative to the shared origin.
        shifted_eigenvalues(:total_level_count) = shifted_eigenvalues(:total_level_count) - hamiltonian_energy_shift
        close(input_file%unit)
        active_level_count = total_level_count
        return
    end subroutine read_mixing_blocks
end module read_mixing_blocks_interface
