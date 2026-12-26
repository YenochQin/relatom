! Evaluate the density matrix element between two configuration state functions.
module csf_density_matrix_element_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: csf_density_matrix_element
contains

    ! Use block-local CSF indices for both sides of the matrix element.
    ! EOL gives sum_t w_t * c(r,t) * c(s,t) for CSFs r and s using the supplied level weights.
    ! The AL density is diagonal with the normalized CSF weights.
    real(real64) function csf_density_matrix_element (extended_optimal_level, bra_csf_index, ket_csf_index, symmetry_block_index)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use scf_iteration_state, only: level_average_weights
        use eigenstate_expansions, only: csf_mixing_coefficients
        use hamiltonian_symmetry_blocks, only: csf_counts_by_block, eigenvector_counts_by_block
        use symmetry_block_offsets, only: eigenvalue_offsets_by_block, mixing_offsets_by_block
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: bra_csf_index
        integer , intent(in) :: ket_csf_index
        integer  :: symmetry_block_index
        logical , intent(in) :: extended_optimal_level

        ! Local declarations
        integer :: level_index, first_level_index, bra_coefficient_index, ket_coefficient_index

        if (extended_optimal_level) then
            csf_density_matrix_element = 0.0_real64
            do level_index = 1, eigenvector_counts_by_block(symmetry_block_index)
                first_level_index = level_index + eigenvalue_offsets_by_block(symmetry_block_index)
                bra_coefficient_index = bra_csf_index + mixing_offsets_by_block(symmetry_block_index) + (level_index - 1)* &
                    csf_counts_by_block( &
                    & symmetry_block_index)
                ket_coefficient_index = ket_csf_index + mixing_offsets_by_block(symmetry_block_index) + (level_index - 1)* &
                    csf_counts_by_block( &
                    & symmetry_block_index)
                csf_density_matrix_element = csf_density_matrix_element + csf_mixing_coefficients(bra_coefficient_index)* &
                    csf_mixing_coefficients(ket_coefficient_index)* &
                    & level_average_weights(first_level_index)
            end do
        else if (bra_csf_index == ket_csf_index) then
            csf_density_matrix_element = level_average_weights(bra_csf_index)
        else
            csf_density_matrix_element = 0.0_real64
        end if

        return
    end function csf_density_matrix_element
end module csf_density_matrix_element_interface
