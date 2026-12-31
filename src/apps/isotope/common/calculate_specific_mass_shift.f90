! Compute specific mass-shift matrix elements and contract them with atomic states.
module calculate_specific_mass_shift_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: calculate_specific_mass_shift, apply_rank_one
contains

    subroutine calculate_specific_mass_shift(angular_cache_write_mode,vinti_integrals,recoil_corrected_vinti_integrals, distributed)
        ! Module dependencies
        use isotope_fixed_groups, only: next_column
        use csf_progress, only: csf_progress_reporter
        use open_isotope_shift_angular_cache_interface, only: finish_angular_cache
        use open_isotope_shift_angular_cache_interface, only: two_body_cache_unit
        use, intrinsic :: iso_fortran_env, only: real64
        use grasp_parameters,    only: max_orbitals
        use sms_contraction, only: sms_pair_weights
        use orbital_csf_basis, only: csf_count
        use angular_coefficient_buffer_state, only: angular_coefficient_count, angular_coefficient_labels, angular_coefficients
        use angular_coefficient_buffer, only: allocate_angular_buffer, release_angular_buffer
        use csf_quantum_queries, only: csf_total_j_code
        use two_electron_angular_coefficients, only: calculate_two_electron_angular_coefficients
        use closed_shell_mcp, only: calculate_closed_shell_mcp
        implicit none (type, external)

        ! Arguments
        logical, intent(in), optional :: distributed
        real(real64), intent(in) :: vinti_integrals(max_orbitals, max_orbitals), &
            & recoil_corrected_vinti_integrals(max_orbitals, max_orbitals)
        integer, intent(in) :: angular_cache_write_mode

        ! Local declarations
        type(csf_progress_reporter) :: progress
        type(sms_pair_weights) :: pair
        integer :: coefficient_index, &
            & column_csf_index,row_csf_index,column_two_j_plus_one, &
            & include_closed_shell_terms

        include_closed_shell_terms = 1
        ! Allocate the angular coefficient buffer.
        call allocate_angular_buffer()
        ! Contract the two-electron mass-shift operator over the CSF pairs.
        column_csf_index = 0
        do while (next_column(column_csf_index,csf_count))
            call progress%report("Isotope specific mass shift", csf_index=column_csf_index, &
                csf_count=csf_count, distributed=distributed)
            column_two_j_plus_one = csf_total_j_code (column_csf_index)
            do row_csf_index = column_csf_index,csf_count
                ! The scalar mass-shift operator couples CSFs of the same J.
                if (csf_total_j_code(row_csf_index) == column_two_j_plus_one) then
                    angular_coefficient_count = 0
                    call calculate_two_electron_angular_coefficients (column_csf_index, row_csf_index, calculate_closed_shell_mcp, &
                        & include_closed_shell_terms, 1)
                    do coefficient_index = 1,angular_coefficient_count
                        call apply_rank_one(pair,angular_cache_write_mode,column_csf_index,row_csf_index, &
                            angular_coefficients(coefficient_index),angular_coefficient_labels(:,coefficient_index), &
                            vinti_integrals,recoil_corrected_vinti_integrals)
                    end do
                end if
            end do
        end do
        if(angular_cache_write_mode==1) call finish_angular_cache(two_body_cache_unit, 2)
        ! Release the angular coefficient buffer.
        call release_angular_buffer()
        return
    end subroutine calculate_specific_mass_shift

    subroutine apply_rank_one(pair,mode,column,row,coefficient,labels,vinti,corrected)
        use iso_fortran_env, only: real64
        use numeric_constants, only: property_cutoff
        use grasp_parameters, only: max_orbitals
        use sms_contraction, only: sms_pair_weights
        use isotope_sms_terms, only: accumulate_term
        use open_isotope_shift_angular_cache_interface, only: write_sms_term,two_body_cache_unit
        type(sms_pair_weights), intent(inout) :: pair
        integer, intent(in) :: mode,column,row,labels(:)
        real(real64), intent(in) :: coefficient,vinti(max_orbitals,max_orbitals),corrected(max_orbitals,max_orbitals)
        if (labels(5)/=1.or..not.(abs(coefficient)>property_cutoff)) return
        associate(a=>labels(1),b=>labels(2),c=>labels(3),d=>labels(4))
            if (mode==1) call write_sms_term(two_body_cache_unit,column,row,coefficient,a,b,c,d)
            call accumulate_term(pair,column,row,coefficient,a,b,c,d,vinti,corrected)
        end associate
    end subroutine
end module calculate_specific_mass_shift_interface
