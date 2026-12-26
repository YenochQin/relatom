! Report the leading CSF contributions to the selected atomic states.
module write_csf_weights_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: write_csf_weights
contains

    ! Print signed coefficients and block-local CSF indices for each level's largest-magnitude contributors.
    subroutine write_csf_weights(write_standard_output)
        ! Module dependencies
        use calculation_file_units, only: summary_output_unit
        use, intrinsic :: iso_fortran_env, only: real64, output_unit
        use atomic_calculation_state, only: requested_level_indices, selected_level_count
        use eigenstate_expansions, only: csf_mixing_coefficients
        use angular_symmetry_labels, only: format_j_label, parity_labels
        use level_symmetry_metadata,          only: packed_block_symmetries
        use hamiltonian_symmetry_blocks, only: csf_counts_by_block
        use symmetry_block_offsets, only: csf_offsets_by_block, eigenvalue_offsets_by_block, mixing_offsets_by_block
        use eol_level_blocks, only: level_block_indices
        implicit none (type, external)

        ! Arguments
        integer :: candidate_csf_index
        logical, intent(in) :: write_standard_output

        ! Local declarations
        integer :: dominant_csf_indices(5)
        integer :: selected_level_index, symmetry_block_index, block_csf_count, csf_offset, eigenvalue_offset, &
            block_mixing_offset, level_mixing_offset, reported_coefficient_count, level_number, two_j_plus_one, &
            parity_label_index, dominant_slot, comparison_slot, csf_index_swap_temp, parity_index
        real(real64) :: coefficient_swap_temp, candidate_coefficient
        real(real64) :: dominant_csf_coefficients(5)

        if (write_standard_output) then
            write (output_unit, '(/,"Weights of major contributors to ASF:"/,/,&
                &"Block Level J Parity      CSF contributions"/)')
        else
            write (summary_output_unit, &
                '(/,"Weights of major contributors to ASF:"/,/,"Block Level J Parity      CSF contributions"/)')
        end if

        do selected_level_index = 1, selected_level_count

            symmetry_block_index = level_block_indices(selected_level_index)
            block_csf_count = csf_counts_by_block(symmetry_block_index)
            csf_offset = csf_offsets_by_block(symmetry_block_index)
            eigenvalue_offset = eigenvalue_offsets_by_block(symmetry_block_index)
            block_mixing_offset = mixing_offsets_by_block(symmetry_block_index)
            level_mixing_offset = block_mixing_offset + (selected_level_index - eigenvalue_offset - 1)*block_csf_count
            reported_coefficient_count = min(5,block_csf_count)                       !Find maximum 5 ... within block
            level_number = requested_level_indices(selected_level_index)
            two_j_plus_one = iabs(packed_block_symmetries(symmetry_block_index))
            if(packed_block_symmetries(symmetry_block_index) >= 0) then
                parity_label_index = 2
            else
                parity_label_index = 1
            end if

            do dominant_slot = 1, reported_coefficient_count
                dominant_csf_coefficients(dominant_slot) = csf_mixing_coefficients(level_mixing_offset + dominant_slot)
                dominant_csf_indices(dominant_slot) = dominant_slot
            end do

            ! Sort the initial candidate coefficients by decreasing magnitude.
            do dominant_slot = 1, reported_coefficient_count
                do comparison_slot = dominant_slot + 1, reported_coefficient_count
                    if (abs(dominant_csf_coefficients(comparison_slot)) <= abs(dominant_csf_coefficients(dominant_slot))) cycle
                    coefficient_swap_temp = dominant_csf_coefficients(dominant_slot)
                    dominant_csf_coefficients(dominant_slot) = dominant_csf_coefficients(comparison_slot)
                    dominant_csf_coefficients(comparison_slot) = coefficient_swap_temp
                    csf_index_swap_temp = dominant_csf_indices(dominant_slot)
                    dominant_csf_indices(dominant_slot) = dominant_csf_indices(comparison_slot)
                    dominant_csf_indices(comparison_slot) = csf_index_swap_temp
                end do
            end do

            do candidate_csf_index = reported_coefficient_count + 1, block_csf_count
                candidate_coefficient = csf_mixing_coefficients(level_mixing_offset + candidate_csf_index)
                if (candidate_coefficient==0.0_real64 .or. &
                    & abs(candidate_coefficient)<=abs(dominant_csf_coefficients(reported_coefficient_count))) cycle
                ! Insert a candidate that exceeds the smallest retained magnitude.
                do comparison_slot = 1, reported_coefficient_count
                    if (abs(candidate_coefficient) <= abs(dominant_csf_coefficients(comparison_slot))) cycle
                    dominant_csf_coefficients(reported_coefficient_count:1+comparison_slot:(-1)) = &
                        & dominant_csf_coefficients(reported_coefficient_count-1:comparison_slot:(-1))
                    dominant_csf_indices(reported_coefficient_count:1+comparison_slot:(-1)) = &
                        & dominant_csf_indices(reported_coefficient_count-1:comparison_slot:(-1))
                    dominant_csf_coefficients(comparison_slot) = candidate_coefficient
                    dominant_csf_indices(comparison_slot) = candidate_csf_index
                    exit
                end do
            end do

            parity_index =  parity_label_index

            if (write_standard_output) then
                write (output_unit, '(i3,1x,i5,2x,2a,5(3x,f8.4))') symmetry_block_index, level_number, &
                    & format_j_label(two_j_plus_one), &
                    & parity_labels(parity_index), (dominant_csf_coefficients(dominant_slot),dominant_slot&
                    =1,reported_coefficient_count)
                write (output_unit, '(19x,5(3x,i8))') (dominant_csf_indices(dominant_slot),dominant_slot=1, &
                    reported_coefficient_count)
            else

                write (summary_output_unit, '(i3,1x,i5,2x,2a,5(3x,f8.4))') symmetry_block_index, level_number, &
                    & format_j_label(two_j_plus_one), parity_labels(parity_index), (dominant_csf_coefficients(dominant_slot), &
                        dominant_slot=1,&
                    reported_coefficient_count)
                write (summary_output_unit, '(19x,5(3x,i8))') (dominant_csf_indices(dominant_slot),dominant_slot=1, &
                    reported_coefficient_count)
            end if
        end do

        return
    end subroutine write_csf_weights
end module write_csf_weights_interface
