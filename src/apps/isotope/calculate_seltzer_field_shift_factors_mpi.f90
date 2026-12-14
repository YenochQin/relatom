! Distribute the Seltzer field-shift matrix-element calculation across MPI ranks.
module seltzer_field_shift_mpi
    implicit none (type, external)

    ! Module interface
    private
    public :: calculate_seltzer_field_shift_factors_mpi
contains

    ! Evaluate angular coefficients as needed for the assigned CSF columns.
    subroutine calculate_seltzer_field_shift_factors_mpi(angular_cache_write_mode,contact_density_integrals,total_nms_integrals, &
        & radius_integrals,radius_squared_integrals,inverse_radius_integrals, &
        inverse_radius_squared_integrals,leading_nms_integrals,orbital_density_profiles,level_density_profiles, &
            & nuclear_density_point_count)
        ! Module dependencies
        use csf_progress, only: csf_progress_reporter
        use, intrinsic :: iso_fortran_env, only: real64
        use grasp_parameters, only: orbital_index_radix, max_orbitals
        use debug_output_settings, only: matrix_element_screening_cutoff
        use eigenstate_expansions, only: csf_mixing_coefficients
        use orbital_csf_basis, only: csf_count, max_orbitals, orbital_count, orbital_kappa
        use selected_level_indices, only: active_level_count
        use isotope_shift_options, only: contact_density_by_level, total_nms_by_level, radius_by_level, &
            & radius_squared_by_level, inverse_radius_by_level, inverse_radius_squared_by_level, leading_nms_by_level, &
            & leading_sms_by_level, total_sms_by_level
        use mpi_state,            only: mpi_rank, mpi_process_count
        use angular_coefficient_buffer, only: manage_angular_coefficient_buffer
        use csf_quantum_queries, only: csf_occupation, csf_parity_code, csf_total_j_code
        use one_electron_scalar_coefficients, only: calculate_one_electron_scalar_coefficients
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: angular_cache_write_mode, nuclear_density_point_count
        real(real64), intent(in) :: contact_density_integrals(max_orbitals, max_orbitals), &
            & total_nms_integrals(max_orbitals, max_orbitals), &
            radius_integrals(max_orbitals, max_orbitals), radius_squared_integrals(max_orbitals, max_orbitals), &
            inverse_radius_integrals(max_orbitals, max_orbitals), inverse_radius_squared_integrals(max_orbitals, max_orbitals), &
            leading_nms_integrals(max_orbitals, max_orbitals)
        real(real64), intent(out) :: level_density_profiles(active_level_count, nuclear_density_point_count)
        real(real64), intent(in) :: orbital_density_profiles(max_orbitals, max_orbitals, nuclear_density_point_count)

        ! Local constants

        ! Local declarations
        type(csf_progress_reporter) :: progress
        real(real64) :: shell_coefficients(max_orbitals), stored_shell_coefficients(max_orbitals)
        real(real64) :: level_density_profile_contribution(nuclear_density_point_count), &
            & csf_pair_density_profile(nuclear_density_point_count)
        real(real64) :: contact_density_element, total_nms_element, radius_element, radius_squared_element, &
            & inverse_radius_element,     &
            inverse_radius_squared_element, leading_nms_element, contact_density_contribution, total_nms_contribution, &
                & radius_contribution,     &
            radius_squared_contribution, inverse_radius_contribution, inverse_radius_squared_contribution, &
                & leading_nms_contribution, weighted_mixing_product,      &
            csf_pair_weight
        logical :: has_contributing_coefficient
        integer :: contributing_orbitals(max_orbitals)
        integer :: operator_rank, operator_parity, include_closed_shell_terms, column_csf_index, &
            & column_two_j_plus_one, row_csf_index, bra_orbital_index, &
            & ket_orbital_index, &
            & occupation_orbital_index, level_index
        integer :: diagonal_orbital_index
        integer :: radial_index, level_coefficient_offset, coefficient_count, column_orbital_occupation, &
            & row_orbital_occupation, differing_subshell_count

        level_density_profiles(:,:) = 0.0_real64
        operator_rank = 0
        operator_parity = 1
        include_closed_shell_terms = 1

        call manage_angular_coefficient_buffer (1)

        do column_csf_index = mpi_rank + 1, csf_count, mpi_process_count
            if (mpi_rank == 0) call progress%report("Isotope one-body factors (Seltzer)", csf_index=column_csf_index, &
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
                        if (iabs(column_orbital_occupation - row_orbital_occupation) > 1) then
                            differing_subshell_count = 3
                            exit
                        end if
                        differing_subshell_count = differing_subshell_count + 1
                        if (differing_subshell_count > 2) exit
                    end do
                    if (differing_subshell_count /= 0 .and. differing_subshell_count /= 2) cycle
                    if (differing_subshell_count == 0 .and. column_csf_index /= row_csf_index) cycle

                    contact_density_element = 0.0_real64
                    total_nms_element = 0.0_real64
                    radius_element = 0.0_real64
                    radius_squared_element = 0.0_real64
                    inverse_radius_element = 0.0_real64
                    inverse_radius_squared_element = 0.0_real64
                    leading_nms_element = 0.0_real64
                    csf_pair_density_profile(:) = 0.0_real64
                    has_contributing_coefficient = .false.

                    call calculate_one_electron_scalar_coefficients(column_csf_index,row_csf_index,bra_orbital_index, &
                        & ket_orbital_index,shell_coefficients)
                    if (bra_orbital_index /= 0) then
                        if (bra_orbital_index == ket_orbital_index) then
                            coefficient_count = 0
                            do diagonal_orbital_index = 1,orbital_count
                                if (abs (shell_coefficients(diagonal_orbital_index)) > matrix_element_screening_cutoff) then
                                    coefficient_count = coefficient_count + 1
                                    stored_shell_coefficients(coefficient_count) = shell_coefficients(diagonal_orbital_index)
                                    contributing_orbitals(coefficient_count) = diagonal_orbital_index
                                    contact_density_element = contact_density_element + &
                                        & contact_density_integrals(diagonal_orbital_index,diagonal_orbital_index)* &
                                        & shell_coefficients(diagonal_orbital_index)
                                    do radial_index = 2,nuclear_density_point_count
                                        csf_pair_density_profile(radial_index)=csf_pair_density_profile(radial_index) &
                                            & +orbital_density_profiles(diagonal_orbital_index,diagonal_orbital_index, &
                                            & radial_index)*shell_coefficients(diagonal_orbital_index)
                                    end do
                                    total_nms_element = total_nms_element + total_nms_integrals(diagonal_orbital_index, &
                                        & diagonal_orbital_index)*shell_coefficients(diagonal_orbital_index)
                                    radius_element = radius_element + radius_integrals(diagonal_orbital_index, &
                                        & diagonal_orbital_index)*shell_coefficients(diagonal_orbital_index)
                                    radius_squared_element = radius_squared_element + &
                                        & radius_squared_integrals(diagonal_orbital_index,diagonal_orbital_index)* &
                                        & shell_coefficients(diagonal_orbital_index)
                                    inverse_radius_element = inverse_radius_element + &
                                        & inverse_radius_integrals(diagonal_orbital_index,diagonal_orbital_index)* &
                                        & shell_coefficients(diagonal_orbital_index)
                                    inverse_radius_squared_element = inverse_radius_squared_element + &
                                        & inverse_radius_squared_integrals(diagonal_orbital_index, &
                                            & diagonal_orbital_index)*shell_coefficients(diagonal_orbital_index)
                                    leading_nms_element = leading_nms_element + leading_nms_integrals(diagonal_orbital_index, &
                                        & diagonal_orbital_index)*shell_coefficients(diagonal_orbital_index)
                                    has_contributing_coefficient = .true.
                                end if
                            end do
                        else
                            if (abs (shell_coefficients(1)) > matrix_element_screening_cutoff) then
                                if (orbital_kappa(bra_orbital_index)==orbital_kappa(ket_orbital_index)) then
                                    contact_density_element = contact_density_element + &
                                        & contact_density_integrals(bra_orbital_index, &
                                        & ket_orbital_index)*shell_coefficients(1)
                                    do radial_index = 2,nuclear_density_point_count
                                        csf_pair_density_profile(radial_index)=csf_pair_density_profile(radial_index) &
                                            & +orbital_density_profiles(bra_orbital_index, &
                                            & ket_orbital_index,radial_index)* &
                                            & shell_coefficients(1)
                                    end do
                                    total_nms_element = total_nms_element + total_nms_integrals(bra_orbital_index, &
                                        & ket_orbital_index)* &
                                        & shell_coefficients(1)
                                    radius_element = radius_element + radius_integrals(bra_orbital_index, &
                                        & ket_orbital_index)*shell_coefficients(1)
                                    radius_squared_element = radius_squared_element + radius_squared_integrals(bra_orbital_index, &
                                        & ket_orbital_index)*shell_coefficients(1)
                                    inverse_radius_element = inverse_radius_element + inverse_radius_integrals(bra_orbital_index, &
                                        & ket_orbital_index)*shell_coefficients(1)
                                    inverse_radius_squared_element = inverse_radius_squared_element + &
                                        & inverse_radius_squared_integrals(bra_orbital_index, &
                                            & ket_orbital_index)*shell_coefficients(1)
                                    leading_nms_element = leading_nms_element + leading_nms_integrals(bra_orbital_index, &
                                        & ket_orbital_index)*shell_coefficients(1)
                                    has_contributing_coefficient = .true.
                                end if
                            end if
                        end if
                    end if
                    if (.not. has_contributing_coefficient) cycle
                    if (abs(contact_density_element) <= matrix_element_screening_cutoff .and. &
                        abs(total_nms_element) <= matrix_element_screening_cutoff .and. &
                        abs(radius_element) <= matrix_element_screening_cutoff .and. &
                        abs(radius_squared_element) <= matrix_element_screening_cutoff .and. &
                        abs(inverse_radius_element) <= matrix_element_screening_cutoff .and. &
                        abs(inverse_radius_squared_element) <= matrix_element_screening_cutoff .and. &
                        abs(leading_nms_element) <= matrix_element_screening_cutoff .and. &
                        all(abs(csf_pair_density_profile(:)) <= matrix_element_screening_cutoff)) cycle
                    if (row_csf_index == column_csf_index) then
                        csf_pair_weight = 1.0_real64
                    else
                        csf_pair_weight = 2.0_real64
                    end if
                    do level_index = 1,active_level_count
                        level_coefficient_offset = (level_index-1)*csf_count
                        weighted_mixing_product = csf_pair_weight * &
                            & csf_mixing_coefficients(column_csf_index+level_coefficient_offset)* &
                            & csf_mixing_coefficients(row_csf_index+level_coefficient_offset)
                        contact_density_contribution = weighted_mixing_product*contact_density_element
                        level_density_profile_contribution(:) = weighted_mixing_product*csf_pair_density_profile(:)
                        total_nms_contribution = weighted_mixing_product*total_nms_element
                        radius_contribution = weighted_mixing_product*radius_element
                        radius_squared_contribution = weighted_mixing_product*radius_squared_element
                        inverse_radius_contribution = weighted_mixing_product*inverse_radius_element
                        inverse_radius_squared_contribution = weighted_mixing_product*inverse_radius_squared_element
                        leading_nms_contribution = weighted_mixing_product*leading_nms_element
                        contact_density_by_level(level_index) = contact_density_by_level(level_index) + contact_density_contribution
                        do radial_index = 2,nuclear_density_point_count
                            level_density_profiles(level_index,radial_index) = level_density_profiles(level_index,radial_index) + &
                                & level_density_profile_contribution(radial_index)
                        end do
                        total_nms_by_level(level_index) = total_nms_by_level(level_index) + total_nms_contribution
                        radius_by_level(level_index) = radius_by_level(level_index) + radius_contribution
                        radius_squared_by_level(level_index) = radius_squared_by_level(level_index) + radius_squared_contribution
                        inverse_radius_by_level(level_index) = inverse_radius_by_level(level_index) + inverse_radius_contribution
                        inverse_radius_squared_by_level(level_index) = inverse_radius_squared_by_level(level_index) + &
                            & inverse_radius_squared_contribution
                        leading_nms_by_level(level_index) = leading_nms_by_level(level_index) + leading_nms_contribution
                    end do
                end if
            end do
        end do

        call manage_angular_coefficient_buffer (3)
        return
    end subroutine calculate_seltzer_field_shift_factors_mpi
end module seltzer_field_shift_mpi
