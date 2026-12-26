! Compute specific mass-shift matrix elements and contract them with atomic states.
module calculate_specific_mass_shift_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: calculate_specific_mass_shift
contains

    subroutine calculate_specific_mass_shift(angular_cache_write_mode,vinti_integrals,recoil_corrected_vinti_integrals, distributed)
        ! Module dependencies
        use isotope_fixed_groups, only: next_column
        use csf_progress, only: csf_progress_reporter
        use open_isotope_shift_angular_cache_interface, only: finish_angular_cache, write_sms_term
        use open_isotope_shift_angular_cache_interface, only: two_body_cache_unit
        use debug_output_settings, only: angular_debug_unit, ensure_debug_output
        use, intrinsic :: iso_fortran_env, only: real64
        use grasp_parameters,    only: max_orbitals
        use debug_output_settings, only: matrix_element_screening_cutoff, angular_debug_flags
        use sms_contraction, only: sms_pair_weights, contract_sms_term
        use orbital_csf_basis, only: csf_count, orbital_principal_n, orbital_symmetry_labels
        use angular_coefficient_buffer_state, only: angular_coefficient_count, angular_coefficient_labels, angular_coefficients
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

        ! Local declarations
        type(csf_progress_reporter) :: progress
        type(sms_pair_weights) :: pair
        real(real64) :: angular_coefficient
        integer :: coefficient_index, tensor_rank, &
            & column_csf_index,row_csf_index,column_two_j_plus_one, &
            & orbital_a,orbital_b,orbital_c,orbital_d,include_closed_shell_terms

        include_closed_shell_terms = 1
        ! Allocate the angular coefficient buffer.
        call manage_angular_coefficient_buffer (1)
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
                                        &1a2,") = ",es20.12e3)') tensor_rank,column_csf_index,row_csf_index, &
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
                                call contract_sms_term(pair, column_csf_index, row_csf_index, angular_coefficient, &
                                    orbital_a, orbital_b, orbital_c, orbital_d, vinti_integrals, &
                                    recoil_corrected_vinti_integrals)
                            end if
                        end if
                    end do
                end if
            end do
        end do
        if(angular_cache_write_mode==1) call finish_angular_cache(two_body_cache_unit, 2)
        ! Release the angular coefficient buffer.
        call manage_angular_coefficient_buffer (3)
        return
    end subroutine calculate_specific_mass_shift
end module calculate_specific_mass_shift_interface
