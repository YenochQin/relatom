! Evaluate the electronic factors in the Seltzer expansion of the field shift.
module seltzer_field_shift
    implicit none (type, external)

    ! Module interface
    private
    public :: calculate_seltzer_field_shift_factors
contains

    subroutine calculate_seltzer_field_shift_factors(angular_cache_write_mode,contact_density_integrals, &
        & total_nms_integrals,radius_integrals, &
        radius_squared_integrals,inverse_radius_integrals,inverse_radius_squared_integrals,leading_nms_integrals, &
        orbital_density_profiles,nuclear_density_point_count, distributed)
        ! Module dependencies
        use isotope_fixed_groups, only: next_column
        use field_shift_contraction, only: contract_field_pair
        use csf_progress, only: csf_progress_reporter
        use open_isotope_shift_angular_cache_interface, only: finish_angular_cache, write_one_body_pair
        use open_isotope_shift_angular_cache_interface, only: one_body_cache_unit
        use, intrinsic :: iso_fortran_env, only: real64
        use grasp_parameters, only: max_orbitals
        use numeric_constants, only: matrix_element_screening_cutoff => property_cutoff
        use orbital_csf_basis, only: csf_count, max_orbitals, orbital_count, orbital_kappa
        use angular_coefficient_buffer, only: allocate_angular_buffer, release_angular_buffer
        use csf_quantum_queries, only: csf_total_j_code
        use one_electron_scalar_coefficients, only: calculate_one_electron_scalar_coefficients
        implicit none (type, external)

        ! Local declarations
        type(csf_progress_reporter) :: progress

        ! Arguments
        logical, intent(in), optional :: distributed
        integer, intent(in) :: nuclear_density_point_count
        real(real64), intent(in) :: contact_density_integrals(max_orbitals, max_orbitals), &
            & total_nms_integrals(max_orbitals, max_orbitals), &
            radius_integrals(max_orbitals, max_orbitals), radius_squared_integrals(max_orbitals, max_orbitals), &
            inverse_radius_integrals(max_orbitals, max_orbitals), inverse_radius_squared_integrals(max_orbitals, max_orbitals), &
            leading_nms_integrals(max_orbitals, max_orbitals)
        real(real64), intent(in) :: orbital_density_profiles(max_orbitals, max_orbitals, nuclear_density_point_count)
        integer, intent(in) :: angular_cache_write_mode

        ! Local declarations
        real(real64) :: shell_coefficients(max_orbitals), stored_shell_coefficients(max_orbitals)
        real(real64) :: csf_pair_density_profile(nuclear_density_point_count)
        real(real64) :: contact_density_element, total_nms_element, radius_element, radius_squared_element, &
            & inverse_radius_element,     &
            inverse_radius_squared_element, leading_nms_element
        integer :: column_csf_index, row_csf_index, bra_orbital_index, ket_orbital_index
        integer :: contributing_orbitals(max_orbitals), coefficient_count, column_two_j_plus_one
        integer :: radial_index
        integer :: diagonal_orbital_index

        call allocate_angular_buffer()
        ! Contract scalar one-electron matrix elements over the CSF pairs.
        column_csf_index = 0
        do while (next_column(column_csf_index,csf_count))
            call progress%report("Isotope one-body factors (Seltzer)", csf_index=column_csf_index, &
                csf_count=csf_count, distributed=distributed)
            column_two_j_plus_one = csf_total_j_code (column_csf_index)

            do row_csf_index = column_csf_index,csf_count
                ! Matrix elements are diagonal in J
                if (csf_total_j_code(row_csf_index) == column_two_j_plus_one) then
                    ! Initialise the accumulator
                    contact_density_element = 0.0_real64
                    total_nms_element = 0.0_real64
                    radius_element = 0.0_real64
                    radius_squared_element = 0.0_real64
                    inverse_radius_element = 0.0_real64
                    inverse_radius_squared_element = 0.0_real64
                    leading_nms_element = 0.0_real64
                    csf_pair_density_profile(:) = 0.0_real64
                    call calculate_one_electron_scalar_coefficients(column_csf_index,row_csf_index,bra_orbital_index, &
                        & ket_orbital_index, &
                        & shell_coefficients)
                    if (bra_orbital_index /= 0) then
                        if (bra_orbital_index == ket_orbital_index) then
                            coefficient_count = 0
                            do diagonal_orbital_index = 1,orbital_count
                                if (abs (shell_coefficients(diagonal_orbital_index)) > matrix_element_screening_cutoff) then
                                    coefficient_count = coefficient_count + 1
                                    stored_shell_coefficients(coefficient_count) = shell_coefficients(diagonal_orbital_index)
                                    contributing_orbitals(coefficient_count) = diagonal_orbital_index
                                    contact_density_element = contact_density_element + &
                                        & contact_density_integrals(diagonal_orbital_index, &
                                            & diagonal_orbital_index)*shell_coefficients(diagonal_orbital_index)
                                    do radial_index = 2,nuclear_density_point_count
                                        csf_pair_density_profile(radial_index) = csf_pair_density_profile(radial_index)+ &
                                            & orbital_density_profiles(diagonal_orbital_index,diagonal_orbital_index,radial_index)*&
                                            shell_coefficients(diagonal_orbital_index)
                                    end do
                                    total_nms_element = total_nms_element + total_nms_integrals(diagonal_orbital_index, &
                                        & diagonal_orbital_index)*shell_coefficients(diagonal_orbital_index)
                                    radius_element = radius_element + radius_integrals(diagonal_orbital_index, &
                                        & diagonal_orbital_index)* &
                                        & shell_coefficients(diagonal_orbital_index)
                                    radius_squared_element = radius_squared_element + &
                                        & radius_squared_integrals(diagonal_orbital_index, &
                                            & diagonal_orbital_index)*shell_coefficients(diagonal_orbital_index)
                                    inverse_radius_element = inverse_radius_element + &
                                        & inverse_radius_integrals(diagonal_orbital_index, &
                                            & diagonal_orbital_index)*shell_coefficients(diagonal_orbital_index)
                                    inverse_radius_squared_element = inverse_radius_squared_element + &
                                        & inverse_radius_squared_integrals(diagonal_orbital_index,diagonal_orbital_index)* &
                                        & shell_coefficients(diagonal_orbital_index)
                                    leading_nms_element = leading_nms_element + leading_nms_integrals(diagonal_orbital_index, &
                                        & diagonal_orbital_index)*shell_coefficients(diagonal_orbital_index)
                                end if
                            end do
                            if (angular_cache_write_mode == 1) call write_one_body_pair(one_body_cache_unit, &
                                column_csf_index,row_csf_index,stored_shell_coefficients(:coefficient_count), &
                                contributing_orbitals(:coefficient_count),contributing_orbitals(:coefficient_count))
                        else
                            if (abs (shell_coefficients(1)) > matrix_element_screening_cutoff) then
                                if (orbital_kappa(bra_orbital_index)==orbital_kappa(ket_orbital_index)) then
                                    if (angular_cache_write_mode == 1) call write_one_body_pair(one_body_cache_unit, &
                                        column_csf_index,row_csf_index,shell_coefficients(:1), &
                                        [bra_orbital_index],[ket_orbital_index])
                                    contact_density_element = contact_density_element + &
                                        & contact_density_integrals(bra_orbital_index,ket_orbital_index)*shell_coefficients(1)
                                    do radial_index = 2,nuclear_density_point_count
                                        csf_pair_density_profile(radial_index) = csf_pair_density_profile(radial_index)+ &
                                            & orbital_density_profiles(bra_orbital_index,ket_orbital_index,radial_index)*&
                                            shell_coefficients(1)
                                    end do
                                    total_nms_element = total_nms_element + total_nms_integrals(bra_orbital_index, &
                                        & ket_orbital_index)*shell_coefficients(1)
                                    radius_element = radius_element + radius_integrals(bra_orbital_index,ket_orbital_index)* &
                                        & shell_coefficients(1)
                                    radius_squared_element = radius_squared_element + &
                                        & radius_squared_integrals(bra_orbital_index,ket_orbital_index)*shell_coefficients(1)
                                    inverse_radius_element = inverse_radius_element + &
                                        & inverse_radius_integrals(bra_orbital_index,ket_orbital_index)*shell_coefficients(1)
                                    inverse_radius_squared_element = inverse_radius_squared_element + &
                                        & inverse_radius_squared_integrals(bra_orbital_index, &
                                            & ket_orbital_index)*shell_coefficients(1)
                                    leading_nms_element = leading_nms_element + leading_nms_integrals(bra_orbital_index, &
                                        & ket_orbital_index)*shell_coefficients(1)
                                end if
                            end if
                        end if
                    end if
                    call contract_field_pair(column_csf_index,row_csf_index,contact_density_element,total_nms_element, &
                        radius_element,radius_squared_element,inverse_radius_element,inverse_radius_squared_element, &
                        leading_nms_element, &
                        profile=csf_pair_density_profile)
                end if
            end do
        end do
        if (angular_cache_write_mode==1) call finish_angular_cache(one_body_cache_unit, 1)
        ! Write the cache end record and close the cache when saving.
        ! Release the angular coefficient buffer.
        call release_angular_buffer()
        return
    end subroutine calculate_seltzer_field_shift_factors
end module seltzer_field_shift
