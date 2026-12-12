! Apply the angular factors for a transfer between subshells.
module apply_subshell_transfer_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: apply_subshell_transfer
contains

    ! Sum transfers from subshell i to subshells j with j < i in the same kappa group.
    subroutine apply_subshell_transfer(input_mixing_coefficients,csf_count,level_count,subshell_index,kappa_group_index, &
                & transformation_column,subshell_count, &
        & transformed_mixing_coefficients,global_trace_level)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: output_unit
        use, intrinsic :: iso_fortran_env, only: real64
        use grasp_parameters,   only: orbital_index_radix
        use mcp_coefficient_storage, only: mcp_coefficient_values, mcp_packed_orbital_pairs, mcp_coefficient_end_offsets, &
            mcp_bra_csf_indices, mcp_ket_csf_indices, mcp_coefficient_count, mcp_integral_count
        use biorthogonal_subshell_mapping, only: active_orbitals_by_group, active_orbital_positions_by_group

        ! Procedure interfaces
        use write_matrix_interface, only: write_matrix
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: csf_count, level_count, subshell_count, subshell_index, kappa_group_index, global_trace_level
        real(real64), intent(in) :: input_mixing_coefficients(csf_count, level_count)
        real(real64), intent(in) :: transformation_column(subshell_count)
        real(real64), intent(out) :: transformed_mixing_coefficients(csf_count, level_count)

        ! Local declarations
        integer :: local_trace_level, trace_level, coefficient_count, packed_pair_index, first_orbital_index, &
                & second_orbital_index, target_subshell_position, first_subshell_position, second_subshell_position, &
                & first_coefficient_index, &
            source_subshell_position, bra_csf_index, ket_csf_index, level_index, coefficient_index
        real(real64) :: angular_coefficient, transfer_weight
        local_trace_level = 00
        trace_level = max(local_trace_level,global_trace_level)
        trace_level = 000
        if(trace_level>=10) write(output_unit,*) " Applying a subshell transfer"

        transformed_mixing_coefficients = 0.0_real64
        if (mcp_coefficient_count == 0) return
        ! Locate the angular coefficients for each allowed orbital pair.
        coefficient_count = 0
        do packed_pair_index = 1,mcp_integral_count
            first_orbital_index = mcp_packed_orbital_pairs(packed_pair_index)/orbital_index_radix
            second_orbital_index = mod(mcp_packed_orbital_pairs(packed_pair_index),orbital_index_radix)
            ! Use the positions within the kappa group to select transfers.
            target_subshell_position = active_orbital_positions_by_group(kappa_group_index, &
                active_orbitals_by_group(kappa_group_index,subshell_index))
            first_subshell_position = active_orbital_positions_by_group(kappa_group_index,first_orbital_index)
            second_subshell_position = active_orbital_positions_by_group(kappa_group_index,second_orbital_index)

            if (target_subshell_position==second_subshell_position.and.first_subshell_position<second_subshell_position) then
                if (packed_pair_index==1) then
                    first_coefficient_index = 1
                else
                    first_coefficient_index = mcp_coefficient_end_offsets(packed_pair_index-1) + 1
                end if
                coefficient_count = mcp_coefficient_end_offsets(packed_pair_index) - first_coefficient_index + 1

                do coefficient_index = 1, coefficient_count
                    angular_coefficient = mcp_coefficient_values(first_coefficient_index-1+coefficient_index)
                    source_subshell_position = first_subshell_position
                    transfer_weight = transformation_column(source_subshell_position)*angular_coefficient
                    bra_csf_index = mcp_bra_csf_indices(first_coefficient_index-1+coefficient_index)
                    ket_csf_index = mcp_ket_csf_indices(first_coefficient_index-1+coefficient_index)
                    do level_index =1, level_count
                        transformed_mixing_coefficients(bra_csf_index,level_index) =                                      &
                            transformed_mixing_coefficients(bra_csf_index,level_index) + transfer_weight* &
                & input_mixing_coefficients(ket_csf_index,level_index)
                    end do
                end do
            end if
        end do
        if(trace_level>=100) then
            write(output_unit,*)
            write (output_unit, "(a,/,2(a,i0,:,/))") "Input and output vectors", &
                "subshell_index    = ", subshell_index, "kappa_group_index = ", kappa_group_index
            call write_matrix(input_mixing_coefficients,csf_count,level_count,csf_count,level_count)
            write(output_unit,*)
            call write_matrix(transformed_mixing_coefficients,csf_count,level_count,csf_count,level_count)
            write(output_unit,*)
        end if
        if(trace_level>=10) write(output_unit,*) " Finished the subshell transfer"

        return
    end subroutine apply_subshell_transfer
end module apply_subshell_transfer_interface
