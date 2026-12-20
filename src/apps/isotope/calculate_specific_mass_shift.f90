! Compute specific mass-shift matrix elements and contract them with atomic states.
module calculate_specific_mass_shift_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: calculate_specific_mass_shift
contains

    subroutine calculate_specific_mass_shift(angular_cache_write_mode,vinti_integrals,recoil_corrected_vinti_integrals, distributed)
        ! Module dependencies
        use csf_progress, only: csf_progress_reporter
        use open_isotope_shift_angular_cache_interface, only: finish_angular_cache, write_sms_term
        use calculation_file_units, only: two_body_cache_unit
        use debug_output_settings, only: angular_debug_unit, ensure_debug_output
        use, intrinsic :: iso_fortran_env, only: real64
        use grasp_parameters,    only: max_orbitals
        use debug_output_settings, only: matrix_element_screening_cutoff, angular_debug_flags
        use selected_level_indices, only: active_level_count
        use orbital_csf_basis, only: csf_count, max_orbitals, orbital_principal_n, orbital_symmetry_labels
        use angular_coefficient_buffer_state, only: angular_coefficient_count, angular_coefficient_labels, angular_coefficients
        use eigenstate_expansions, only: csf_mixing_coefficients
        use isotope_shift_options, only: contact_density_by_level, total_nms_by_level, radius_by_level, &
            & radius_squared_by_level, inverse_radius_by_level, inverse_radius_squared_by_level, leading_nms_by_level, &
            & leading_sms_by_level, total_sms_by_level
        use angular_coefficient_buffer, only: manage_angular_coefficient_buffer
        use csf_quantum_queries, only: csf_total_j_code
        use two_electron_angular_coefficients, only: calculate_two_electron_angular_coefficients
        use closed_shell_mcp, only: calculate_closed_shell_mcp
        implicit none (type, external)

        ! Arguments
        logical, intent(in), optional :: distributed
        real(real64), intent(in) :: vinti_integrals(max_orbitals, max_orbitals), &
            & recoil_corrected_vinti_integrals(max_orbitals, max_orbitals)
        integer, intent(in) :: angular_cache_write_mode

        ! Local constants

        ! Local declarations
        type(csf_progress_reporter) :: progress
        real(real64) :: total_sms_contribution, leading_sms_contribution, angular_coefficient
        integer      :: coefficient_index,level_index,tensor_rank,level_coefficient_offset, &
            & column_csf_index,row_csf_index,column_two_j_plus_one, &
            & orbital_a,orbital_b,orbital_c,orbital_d,include_closed_shell_terms

        include_closed_shell_terms = 1
        ! Allocate the angular coefficient buffer.
        call manage_angular_coefficient_buffer (1)
        ! Contract the two-electron mass-shift operator over the CSF pairs.
        do column_csf_index = 1,csf_count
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
                        angular_coefficient = angular_coefficients(coefficient_index)
                        if (abs (angular_coefficient) > matrix_element_screening_cutoff) then
                            orbital_a = angular_coefficient_labels(1,coefficient_index)
                            orbital_b = angular_coefficient_labels(2,coefficient_index)
                            orbital_c = angular_coefficient_labels(3,coefficient_index)
                            orbital_d = angular_coefficient_labels(4,coefficient_index)
                            tensor_rank   = angular_coefficient_labels(5,coefficient_index)
                            ! Retain rank-1 terms in the two-electron tensor coupling.
                            if (angular_coefficient_labels(5,coefficient_index) == 1) then
                                if (angular_debug_flags(2)) then
                                    call ensure_debug_output()
                                    write (angular_debug_unit, &
                                        & '(" V^[(",1i2,")]_[",1i3,",",1i3,"]"," (",1i2,1a2,",",1i2,1a2,";",1i2,1a2,",",1i2,&
                                        &1a2,") = ",1pd19.12)') tensor_rank,column_csf_index,row_csf_index, &
                                        orbital_principal_n(orbital_a),orbital_symmetry_labels(orbital_a), &
                                            & orbital_principal_n(orbital_b), &
                                        & orbital_symmetry_labels(orbital_b),                   &
                                        orbital_principal_n(orbital_c),orbital_symmetry_labels(orbital_c), &
                                            & orbital_principal_n(orbital_d), &
                                        & orbital_symmetry_labels(orbital_d),angular_coefficient
                                end if
                                if (angular_cache_write_mode == 1) call write_sms_term(two_body_cache_unit, &
                                    column_csf_index,row_csf_index,angular_coefficient,orbital_a,orbital_b, &
                                    orbital_c,orbital_d)
                                do level_index = 1,active_level_count
                                    level_coefficient_offset = (level_index-1)*csf_count
                                    leading_sms_contribution = - &
                                        & csf_mixing_coefficients(column_csf_index+level_coefficient_offset)* &
                                        & csf_mixing_coefficients(row_csf_index+level_coefficient_offset) &
                                        * angular_coefficient                                    &
                                        * vinti_integrals (angular_coefficient_labels(1,coefficient_index), &
                                            & angular_coefficient_labels(3, &
                                            & coefficient_index)) &
                                        * vinti_integrals (angular_coefficient_labels(2,coefficient_index), &
                                            & angular_coefficient_labels(4,coefficient_index))
                                    total_sms_contribution = - csf_mixing_coefficients(column_csf_index+level_coefficient_offset)* &
                                        & csf_mixing_coefficients(row_csf_index+level_coefficient_offset) &
                                        * angular_coefficient                                    &
                                        * ( recoil_corrected_vinti_integrals(angular_coefficient_labels(1,coefficient_index), &
                                            & angular_coefficient_labels(3,coefficient_index)) &
                                        * vinti_integrals (angular_coefficient_labels(2,coefficient_index), &
                                            & angular_coefficient_labels(4, &
                                            & coefficient_index)) &
                                        + recoil_corrected_vinti_integrals(angular_coefficient_labels(2,coefficient_index), &
                                            & angular_coefficient_labels(4,coefficient_index)) &
                                        * vinti_integrals (angular_coefficient_labels(1,coefficient_index), &
                                            & angular_coefficient_labels(3, &
                                            & coefficient_index)) )/2.0_real64
                                    if (row_csf_index/=column_csf_index) then
                                        total_sms_contribution = 2.0_real64 * total_sms_contribution
                                        leading_sms_contribution = 2.0_real64 * leading_sms_contribution
                                    end if
                                    leading_sms_by_level(level_index) = leading_sms_by_level(level_index) + leading_sms_contribution
                                    total_sms_by_level(level_index) = total_sms_by_level(level_index) + total_sms_contribution
                                end do
                            end if
                        end if
                    end do
                end if
            end do
        end do
        if(angular_cache_write_mode==1) call finish_angular_cache(two_body_cache_unit, 2)
        ! Write the cache end record and close the cache when saving.
        ! Release the angular coefficient buffer.
        call manage_angular_coefficient_buffer (3)
        return
    end subroutine calculate_specific_mass_shift
end module calculate_specific_mass_shift_interface
