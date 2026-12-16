module read_ci_level_selection_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: read_ci_level_selection
contains

    ! Print the signed coefficients and CSF indices for up to five largest-magnitude terms per selected level.
    subroutine read_ci_level_selection(block_two_j_plus_one, block_parity_sign)
        ! Module dependencies
        use calculation_file_units, only: summary_output_unit
        use, intrinsic :: iso_fortran_env, only: real64
        use eigenstate_expansions, only: csf_mixing_coefficients
        use angular_symmetry_labels, only: format_j_label, format_level_label, parity_labels
        use orbital_csf_basis, only: csf_count
        use selected_level_indices, only: active_level_indices, active_level_count
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: block_two_j_plus_one, block_parity_sign

        ! Local declarations
        integer :: dominant_coefficient_indices(5)
        real(real64) :: dominant_coefficient_magnitudes(5)

        real(real64) :: coefficient_magnitude
        integer :: mixing_coefficient_index, dominant_slot, shifted_dominant_slot, level_mixing_offset, level_mixing_end, &
            printed_dominant_count, level_position, selected_level_index, parity_label_index
        !
        write (summary_output_unit,'(/"Weights of major contributors to ASF:"//"Level J Parity      CSF contributions"/)')
        printed_dominant_count = 5
        if (csf_count < 5) printed_dominant_count = csf_count
        do level_position = 1,active_level_count
            selected_level_index = active_level_indices(level_position)
            ! Zero amplitudes still need valid CSF indices when fewer than five entries are nonzero.
            dominant_coefficient_magnitudes = -1.0_real64
            dominant_coefficient_indices = 0
            level_mixing_offset = (level_position-1)*csf_count
            level_mixing_end   = level_position*csf_count
            do mixing_coefficient_index = level_mixing_offset+1, level_mixing_end
                coefficient_magnitude = abs(csf_mixing_coefficients(mixing_coefficient_index))
                if (coefficient_magnitude > dominant_coefficient_magnitudes(5)) then
                    ! ... the weight needs to be inserted
                    do dominant_slot = 1,5
                        if ( coefficient_magnitude > dominant_coefficient_magnitudes(dominant_slot) ) then
                            if (dominant_slot < 5) then
                                ! ... shift right
                                do shifted_dominant_slot = 5, dominant_slot+1,-1
                                    dominant_coefficient_magnitudes(shifted_dominant_slot) = &
                                        dominant_coefficient_magnitudes(shifted_dominant_slot-1)
                                    dominant_coefficient_indices(shifted_dominant_slot) = &
                                        dominant_coefficient_indices(shifted_dominant_slot-1)
                                end do
                            end if
                            ! ...  insert the element
                            dominant_coefficient_magnitudes(dominant_slot) = coefficient_magnitude
                            dominant_coefficient_indices(dominant_slot) = mixing_coefficient_index
                            exit
                        end if
                    end do
                end if
            end do
            ! Print first five elements of list.
            parity_label_index = (block_parity_sign + 3 ) / 2
            write (summary_output_unit,'(a4,1x,2a,5(3x,f8.5))') format_level_label(selected_level_index), &
                format_j_label(block_two_j_plus_one), &
                parity_labels(parity_label_index), &
                (csf_mixing_coefficients(dominant_coefficient_indices(dominant_slot)),dominant_slot = 1,printed_dominant_count)
            write (summary_output_unit,'(13x,5(i11))') (dominant_coefficient_indices(dominant_slot)-level_mixing_offset, &
                dominant_slot = 1,printed_dominant_count)
        end do
        ! Deallocate storage for local arrays
        return

    end subroutine read_ci_level_selection
end module read_ci_level_selection_interface
