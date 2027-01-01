! Load level energies and mixing coefficients from the selected block-structured mixing file.
module read_mixing_blocks_interface
    ! Module dependencies
    use, intrinsic :: iso_fortran_env, only: real64
    use jj2lsj_basis_blocks, only: mixing_block, max_symmetry_blocks, build_mixing_layout
    implicit none (type, external)

    ! Module interface
    private
    public :: read_mixing_blocks, release_mixing_blocks, mixing_blocks

    ! Module state
    type(mixing_block), protected :: mixing_blocks(max_symmetry_blocks)
    real(real64), allocatable, target :: coefficients(:)
contains

    subroutine read_mixing_blocks(state_name, mixing_file_kind)
        ! Module dependencies
        use terminal_output, only: report_mixing_counts, report_mixing_heading, report_mixing_block
        use mixing_file_format, only: mixing_file, open_mixing_input, next_mixing_block, &
            read_mixing_levels, assemble_mixing_block
        use csf_descriptor_reader, only: loaded_csf_basis_id
        use run_report, only: terminal_report, stage_input
        use calculation_state_files, only: mixing_input_path
        use atomic_calculation_state, only: electron_count
        use eigenstate_expansions, only: hamiltonian_energy_shift, shifted_eigenvalues
        use orbital_csf_basis, only: csf_count, orbital_count
        use csf_quantum_queries, only: csf_total_j_code, csf_parity_code
        use selected_level_indices, only: active_level_indices, active_level_count
        use level_symmetry_metadata, only: level_parity_signs, level_two_j_plus_one
        use csf_basis_blocks, only: basis_block_count, cumulative_csf_counts
        implicit none (type, external)

        ! Arguments and local declarations
        integer :: mix_electron_count, mix_orbital_count
        integer , intent(in) :: mixing_file_kind
        character(*), intent(in) :: state_name
        type(terminal_report) :: report
        integer :: total_csf_count, block_count, expected_block_index, block_index
        integer :: block_csf_count, block_level_count, two_j_plus_one, parity_sign
        integer :: total_level_count, energy_shift_csf_count, status
        real(real64) :: csf_weighted_energy_shift
        character(:), allocatable :: mixing_file_path
        type(mixing_file) :: input_file

        mixing_file_path = mixing_input_path(state_name, mixing_file_kind == 0)
        call open_mixing_input(input_file, mixing_file_path, loaded_csf_basis_id)
        mix_electron_count = input_file%electron_count
        mix_orbital_count = input_file%orbital_count
        total_csf_count = input_file%csf_count
        total_level_count = input_file%level_count
        block_count = input_file%block_count

        if (mix_electron_count /= electron_count .or. total_csf_count /= csf_count .or. &
            mix_orbital_count < orbital_count .or. block_count /= basis_block_count) then
            error stop "JJ2LSJ mixing header does not match descriptor basis"
        end if
        if (total_level_count < 1 .or. total_level_count > csf_count) error stop "JJ2LSJ invalid mixing level count"
        call report_mixing_counts(electron_count, total_csf_count, mix_orbital_count, block_count, "mix_orbital_count")
        call build_mixing_layout(input_file, mixing_blocks)
        allocate(coefficients(input_file%coefficient_count), stat=status)
        if (status /= 0) error stop "JJ2LSJ cannot allocate compact mixing coefficients"
        allocate(shifted_eigenvalues(total_level_count), active_level_indices(total_level_count), &
            level_two_j_plus_one(total_level_count), level_parity_signs(total_level_count))

        energy_shift_csf_count = 0
        csf_weighted_energy_shift = 0.0_real64

        call report_mixing_heading(stored=.false.)
        do expected_block_index = 1, block_count

            call next_mixing_block(input_file, block_index, block_csf_count, block_level_count, two_j_plus_one, parity_sign)
            call report_mixing_block(block_index, block_csf_count, block_level_count, two_j_plus_one, parity_sign, stored=.false.)
            associate (part => mixing_blocks(expected_block_index))
                if (expected_block_index /= block_index .or. part%last_csf /= cumulative_csf_counts(expected_block_index)) &
                    error stop "JJ2LSJ mixing block does not match descriptor CSF partition"
                if (two_j_plus_one /= csf_total_j_code(part%first_csf) .or. parity_sign /= csf_parity_code(part%first_csf)) &
                    error stop "JJ2LSJ mixing block does not match descriptor symmetry"

                call read_mixing_levels(input_file, active_level_indices(part%first_level:part%last_level), &
                    hamiltonian_energy_shift, shifted_eigenvalues(part%first_level:part%last_level))
                call assemble_mixing_block(input_file, shifted_eigenvalues(part%first_level:part%last_level), &
                    level_two_j_plus_one(part%first_level:part%last_level), level_parity_signs(part%first_level:part%last_level), &
                    coefficients(part%offset+1:part%end_offset), block_csf_count, two_j_plus_one, parity_sign, &
                    hamiltonian_energy_shift, csf_weighted_energy_shift, energy_shift_csf_count)
                ! Publish the view only after every column of this block has been read.
                part%values(part%first_csf:part%last_csf,part%first_level:part%last_level) => &
                    coefficients(part%offset+1:part%end_offset)
            end associate
        end do

        hamiltonian_energy_shift = csf_weighted_energy_shift/energy_shift_csf_count

        if (total_csf_count /= energy_shift_csf_count) call report%warning(stage_input, &
            "Not all blocks are diagonalized --- Average E not correct")

        ! Express all retained energies relative to the shared origin.
        shifted_eigenvalues(:total_level_count) = shifted_eigenvalues(:total_level_count) - hamiltonian_energy_shift
        close(input_file%unit)
        active_level_count = total_level_count
        return
    end subroutine read_mixing_blocks

    subroutine release_mixing_blocks()

        ! Local declarations
        integer :: b

        do b = 1, size(mixing_blocks)
            nullify(mixing_blocks(b)%values)
        end do
        if (allocated(coefficients)) deallocate(coefficients)
    end subroutine release_mixing_blocks
end module read_mixing_blocks_interface
