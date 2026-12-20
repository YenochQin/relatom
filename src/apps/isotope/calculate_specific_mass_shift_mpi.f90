! Distribute the specific mass-shift matrix-element calculation across MPI ranks.
module calculate_specific_mass_shift_mpi_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: calculate_specific_mass_shift_mpi
contains

    ! Calculate local two-electron contributions for cyclically assigned CSF columns.
    subroutine calculate_specific_mass_shift_mpi(angular_cache_write_mode,vinti_integrals,recoil_corrected_vinti_integrals)
        ! Module dependencies
        use csf_progress, only: csf_progress_reporter
        use, intrinsic :: iso_fortran_env, only: real64
        use grasp_parameters,    only: max_orbitals
        use debug_output_settings, only: matrix_element_screening_cutoff
        use selected_level_indices, only: active_level_count
        use orbital_csf_basis, only: csf_count, max_orbitals, orbital_count
        use angular_coefficient_buffer_state, only: angular_coefficient_count, angular_coefficient_labels, angular_coefficients
        use eigenstate_expansions, only: csf_mixing_coefficients
        use isotope_shift_options, only: contact_density_by_level, total_nms_by_level, radius_by_level, &
            & radius_squared_by_level, inverse_radius_by_level, inverse_radius_squared_by_level, leading_nms_by_level, &
            & leading_sms_by_level, total_sms_by_level
        use mpi_state,            only: mpi_rank, mpi_process_count
        use angular_coefficient_buffer, only: manage_angular_coefficient_buffer
        use csf_quantum_queries, only: csf_occupation, csf_parity_code, csf_total_j_code
        use two_electron_angular_coefficients, only: calculate_two_electron_angular_coefficients
        use closed_shell_mcp, only: calculate_closed_shell_mcp
        implicit none (type, external)

        ! Arguments
        real(real64), intent(in) :: vinti_integrals(max_orbitals, max_orbitals), &
            & recoil_corrected_vinti_integrals(max_orbitals, max_orbitals)
        integer, intent(in) :: angular_cache_write_mode

        ! Local constants

        ! Local declarations
        type(csf_progress_reporter) :: progress
        real(real64) :: weighted_mixing_product(active_level_count)
        real(real64) :: total_sms_contribution, leading_sms_contribution, angular_coefficient, leading_radial_product, &
            & recoil_radial_product, &
            csf_pair_weight, leading_sms_element, total_sms_element
        integer :: level_index,coefficient_index,level_coefficient_offset,column_csf_index,row_csf_index, &
            & column_two_j_plus_one,include_closed_shell_terms, &
            & orbital_a, orbital_b, orbital_c, orbital_d
        integer :: occupation_orbital_index, column_orbital_occupation, row_orbital_occupation, differing_subshell_count

        include_closed_shell_terms = 1
        if (angular_cache_write_mode /= 0) error stop "Only the root serial path can save isotope caches"
        call manage_angular_coefficient_buffer (1)

        do column_csf_index = mpi_rank + 1, csf_count, mpi_process_count
            if (mpi_rank == 0) call progress%report("Isotope specific mass shift", csf_index=column_csf_index, &
                csf_count=csf_count, distributed=.true.)

            column_two_j_plus_one = csf_total_j_code (column_csf_index)
            do row_csf_index = column_csf_index,csf_count
                if (csf_total_j_code(row_csf_index) == column_two_j_plus_one) then
                    if (csf_parity_code(column_csf_index) /= csf_parity_code(row_csf_index)) cycle
                    differing_subshell_count = 0
                    do occupation_orbital_index = 1,orbital_count
                        column_orbital_occupation = csf_occupation(occupation_orbital_index,column_csf_index)
                        row_orbital_occupation = csf_occupation(occupation_orbital_index,row_csf_index)
                        if (column_orbital_occupation == row_orbital_occupation) cycle
                        if (iabs(column_orbital_occupation - row_orbital_occupation) > 2) then
                            differing_subshell_count = 5
                            exit
                        end if
                        differing_subshell_count = differing_subshell_count + iabs(column_orbital_occupation - &
                            & row_orbital_occupation)
                        if (differing_subshell_count > 4) exit
                    end do
                    if (differing_subshell_count > 4 .or. mod(differing_subshell_count,2) /= 0) cycle

                    angular_coefficient_count = 0
                    call calculate_two_electron_angular_coefficients (column_csf_index, row_csf_index, calculate_closed_shell_mcp, &
                        & include_closed_shell_terms, 1)
                    if (angular_coefficient_count == 0) cycle
                    if (row_csf_index == column_csf_index) then
                        csf_pair_weight = 1.0_real64
                    else
                        csf_pair_weight = 2.0_real64
                    end if
                    do level_index = 1,active_level_count
                        level_coefficient_offset = (level_index-1)*csf_count
                        weighted_mixing_product(level_index) = csf_pair_weight * csf_mixing_coefficients(column_csf_index+ &
                            & level_coefficient_offset) * csf_mixing_coefficients(row_csf_index+level_coefficient_offset)
                    end do
                    do coefficient_index = 1,angular_coefficient_count
                        angular_coefficient = angular_coefficients(coefficient_index)
                        if (abs (angular_coefficient) > matrix_element_screening_cutoff) then
                            if (angular_coefficient_labels(5,coefficient_index) == 1) then
                                orbital_a = angular_coefficient_labels(1,coefficient_index)
                                orbital_b = angular_coefficient_labels(2,coefficient_index)
                                orbital_c = angular_coefficient_labels(3,coefficient_index)
                                orbital_d = angular_coefficient_labels(4,coefficient_index)
                                leading_radial_product = vinti_integrals(orbital_a,orbital_c) * vinti_integrals(orbital_b,orbital_d)
                                recoil_radial_product = (recoil_corrected_vinti_integrals(orbital_a,orbital_c) * &
                                    & vinti_integrals(orbital_b,orbital_d) +   &
                                    recoil_corrected_vinti_integrals(orbital_b,orbital_d) * vinti_integrals(orbital_a, &
                                        & orbital_c))/2.0_real64
                                if (leading_radial_product == 0.0_real64 .and. &
                                    recoil_radial_product == 0.0_real64) cycle
                                leading_sms_element = -angular_coefficient * leading_radial_product
                                total_sms_element = -angular_coefficient * recoil_radial_product
                                do level_index = 1,active_level_count
                                    leading_sms_contribution = weighted_mixing_product(level_index) * leading_sms_element
                                    total_sms_contribution = weighted_mixing_product(level_index) * total_sms_element
                                    leading_sms_by_level(level_index) = leading_sms_by_level(level_index) + leading_sms_contribution
                                    total_sms_by_level(level_index) = total_sms_by_level(level_index) + total_sms_contribution
                                end do
                            end if
                        end if
                    end do
                end if
            end do
        end do

        call manage_angular_coefficient_buffer (3)
        return
    end subroutine calculate_specific_mass_shift_mpi
end module calculate_specific_mass_shift_mpi_interface
