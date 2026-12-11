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
        use mixing_file_format, only: validate_mixing_basis
        use csf_descriptor_reader, only: loaded_csf_basis_id
        use, intrinsic :: iso_fortran_env, only: output_unit
        use, intrinsic :: iso_fortran_env, only: real64
        use calculation_state_files, only: mixing_input_path
        use density_parallel, only: density_fail, density_abort
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
        use, intrinsic :: iso_fortran_env, only: int64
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
        integer :: total_csf_count, total_level_count, block_count, level_index, preceding_level_count, &
            preceding_csf_count, preceding_mixing_value_count, energy_shift_csf_count, block_index, file_block_number, &
            block_csf_count, block_level_count, block_two_j_plus_one, block_parity_sign
        real(real64) :: csf_weighted_energy_shift
        character :: mixing_file_path*256
        type(mixing_file) :: input_file

        mixing_file_path = mixing_input_path(state_name, mixing_file_kind == 0)
        call open_mixing_input(input_file, mixing_file_path, loaded_csf_basis_id)
        call validate_mixing_basis(input_file, density_abort)
        total_csf_count = input_file%csf_count
        total_level_count = input_file%level_count
        block_count = input_file%block_count
        if (int(total_csf_count,int64)*total_level_count > huge(csf_count)) &
            call density_fail("Mixing vector size exceeds integer index capacity")
        write (output_unit, *) "  electron_count = ", electron_count
        write (output_unit, *) "  total_csf_count = ", total_csf_count
        write (output_unit, *) "  orbital_count = ", orbital_count
        write (output_unit, *) "  block_count = ", block_count
        write (output_unit, *)

        ! Allocate level data and mixing vectors for the full CSF basis.

        allocate(shifted_eigenvalues(total_level_count))
        allocate(csf_mixing_coefficients(total_csf_count*total_level_count))
        allocate(active_level_indices(total_level_count), stat=storage_status)
        if (storage_status /= 0) error stop "read_mixing_blocks: cannot allocate active_level_indices"
        allocate(level_two_j_plus_one(total_level_count), stat=storage_status)
        if (storage_status /= 0) error stop "read_mixing_blocks: cannot allocate level_two_j_plus_one"
        allocate(level_parity_signs(total_level_count), stat=storage_status)
        if (storage_status /= 0) error stop "read_mixing_blocks: cannot allocate level_parity_signs"

        ! Each block populates only its own CSF segment in the mixing vectors.
        csf_mixing_coefficients(:total_level_count*total_csf_count) = 0.0_real64

        ! Track completed block offsets and accumulate the CSF-weighted block energy shifts.

        preceding_level_count = 0
        preceding_csf_count = 0
        preceding_mixing_value_count = 0
        energy_shift_csf_count = 0
        csf_weighted_energy_shift = 0.0_real64

        write (output_unit, '(A)') "Mixing file blocks (configuration state functions, levels, angular degeneracy and parity)"
        write (output_unit, '(5(1X,A))') "file_block_number", "block_csf_count", "block_level_count", &
            "block_two_j_plus_one", "block_parity_sign"
        do block_index = 1, block_count

            call next_mixing_block(input_file, file_block_number, block_csf_count, block_level_count, block_two_j_plus_one, &
                block_parity_sign)
            write (output_unit, "(1X,I17,1X,I15,1X,I17,1X,I20,1X,I17)") file_block_number, block_csf_count, block_level_count, &
                block_two_j_plus_one, block_parity_sign

            if (block_level_count > 0) then

                call read_mixing_levels(input_file, &
                    active_level_indices(preceding_level_count+1:preceding_level_count+block_level_count), &
                    hamiltonian_energy_shift, &
                    shifted_eigenvalues(preceding_level_count+1:preceding_level_count+block_level_count))
                call assemble_mixing_block(input_file, &
                    shifted_eigenvalues(preceding_level_count+1:preceding_level_count+block_level_count), &
                    level_two_j_plus_one(preceding_level_count+1:preceding_level_count+block_level_count), &
                    level_parity_signs(preceding_level_count+1:preceding_level_count+block_level_count), &
                    csf_mixing_coefficients(preceding_mixing_value_count+preceding_csf_count+1:), &
                    total_csf_count, block_two_j_plus_one, block_parity_sign, hamiltonian_energy_shift, &
                    csf_weighted_energy_shift, energy_shift_csf_count)
            end if

            preceding_level_count = preceding_level_count + block_level_count
            preceding_csf_count = preceding_csf_count + block_csf_count
            preceding_mixing_value_count = preceding_mixing_value_count + block_level_count*total_csf_count

        end do

        ! Validate the assembled mixing vectors before using them for density contraction.

        if (.not.all(ieee_is_finite(csf_mixing_coefficients))) call density_fail("Non-finite mixing coefficients")
        do level_index=1,total_level_count
            if (abs(sum(csf_mixing_coefficients((level_index-1)*total_csf_count+1:level_index*total_csf_count)**2)-1.0_real64) &
                > 1.0e-6_real64) &
                call density_fail("Mixing eigenvector is not normalized")
        end do
        ! Only blocks with selected levels contribute to the CSF-weighted energy shift.
        hamiltonian_energy_shift = csf_weighted_energy_shift/energy_shift_csf_count

        if (total_csf_count /= energy_shift_csf_count) write (output_unit, *) &
            "The average energy includes only symmetry blocks with computed eigenstates."

        ! Express all level energies relative to the common block-weighted shift.
        shifted_eigenvalues(:total_level_count) = shifted_eigenvalues(:total_level_count) - hamiltonian_energy_shift

        close(input_file%unit)

        active_level_count = total_level_count

        return
    end subroutine read_mixing_blocks
end module read_mixing_blocks_interface
