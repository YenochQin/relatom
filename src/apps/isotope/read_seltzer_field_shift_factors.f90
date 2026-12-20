module read_seltzer_field_shift_factors_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: read_seltzer_field_shift_factors
contains

    ! Read cached one-electron angular coefficients and combine them with the orbital matrix elements.
    subroutine read_seltzer_field_shift_factors(contact_density_integrals,total_nms_integrals,radius_integrals, &
        radius_squared_integrals,inverse_radius_integrals,inverse_radius_squared_integrals,                           &
        leading_nms_integrals,orbital_density_profiles,level_density_profiles,nuclear_density_point_count, distributed)
        ! Module dependencies
        use csf_progress, only: csf_progress_reporter
        use open_isotope_shift_angular_cache_interface, only: next_one_body_pair
        use calculation_file_units, only: one_body_cache_unit
        use, intrinsic :: iso_fortran_env, only: real64
        use grasp_parameters, only: max_orbitals
        use selected_level_indices, only: active_level_count
        use isotope_shift_options, only: contact_density_by_level, total_nms_by_level, radius_by_level, &
            & radius_squared_by_level, inverse_radius_by_level, inverse_radius_squared_by_level, leading_nms_by_level, &
            & leading_sms_by_level, total_sms_by_level
        use orbital_csf_basis, only: csf_count, max_orbitals
        use eigenstate_expansions, only: csf_mixing_coefficients
        implicit none (type, external)

        ! Local declarations
        type(csf_progress_reporter) :: progress
        integer :: previous_reported_column
        integer :: coefficient_count

        ! Arguments
        logical, intent(in), optional :: distributed
        integer, intent(in) :: nuclear_density_point_count
        real(real64), intent(in) :: contact_density_integrals(max_orbitals, max_orbitals), &
            & total_nms_integrals(max_orbitals, max_orbitals),  &
            radius_integrals(max_orbitals, max_orbitals), radius_squared_integrals(max_orbitals, max_orbitals), &
            inverse_radius_integrals(max_orbitals, max_orbitals), inverse_radius_squared_integrals(max_orbitals, max_orbitals),  &
            leading_nms_integrals(max_orbitals, max_orbitals)
        real(real64), intent(out)     :: level_density_profiles(active_level_count, nuclear_density_point_count)
        real(real64), intent(in) :: orbital_density_profiles(max_orbitals, max_orbitals, nuclear_density_point_count)

        ! Local constants

        ! Local declarations
        integer :: bra_indices(max_orbitals), ket_indices(max_orbitals)
        real(real64) :: cached_shell_coefficients(max_orbitals)
        real(real64) :: level_density_profile_contribution(nuclear_density_point_count), &
            & csf_pair_density_profile(nuclear_density_point_count)
        real(real64) :: contact_density_element, total_nms_element, radius_element, radius_squared_element, inverse_radius_element
        real(real64) :: inverse_radius_squared_element, leading_nms_element
        real(real64) :: contact_density_contribution, total_nms_contribution, radius_contribution, &
            & radius_squared_contribution, inverse_radius_contribution
        real(real64) :: inverse_radius_squared_contribution, leading_nms_contribution
        integer :: previous_column_csf_index, previous_row_csf_index, bra_orbital_index, ket_orbital_index, &
            & column_csf_index, row_csf_index, coefficient_index, level_index, radial_index, &
            & level_coefficient_offset

        level_density_profiles(:,:) = 0.0_real64

        previous_column_csf_index = 0
        previous_row_csf_index = 0

        previous_reported_column = 0
        do while (next_one_body_pair(one_body_cache_unit,column_csf_index,row_csf_index,coefficient_count, &
            cached_shell_coefficients,bra_indices,ket_indices))
            if (column_csf_index > previous_reported_column) then
                previous_reported_column = column_csf_index
                call progress%report("Isotope one-body factors (Seltzer) from cache", csf_index=column_csf_index, &
                    csf_count=csf_count, distributed=distributed)
            end if
            !
            ! Reset the accumulators when the cache advances to another CSF pair.
            if ((column_csf_index/=previous_column_csf_index).or.(row_csf_index/=previous_row_csf_index)) then
                previous_column_csf_index = column_csf_index
                previous_row_csf_index = row_csf_index
                contact_density_element = 0.0_real64
                total_nms_element = 0.0_real64
                radius_element = 0.0_real64
                radius_squared_element = 0.0_real64
                inverse_radius_element = 0.0_real64
                inverse_radius_squared_element = 0.0_real64
                leading_nms_element = 0.0_real64
                csf_pair_density_profile(:) = 0.0_real64
            end if
            do coefficient_index= 1,coefficient_count
                bra_orbital_index = bra_indices(coefficient_index)
                ket_orbital_index = ket_indices(coefficient_index)
                contact_density_element = contact_density_element + contact_density_integrals(bra_orbital_index, &
                    & ket_orbital_index)*cached_shell_coefficients(coefficient_index)
                do radial_index = 2,nuclear_density_point_count
                    csf_pair_density_profile(radial_index) = csf_pair_density_profile(radial_index) + &
                        & orbital_density_profiles(bra_orbital_index,ket_orbital_index,radial_index)* &
                        cached_shell_coefficients(coefficient_index)
                end do
                total_nms_element = total_nms_element + total_nms_integrals(bra_orbital_index, &
                    & ket_orbital_index)*cached_shell_coefficients(coefficient_index)
                radius_element = radius_element + radius_integrals(bra_orbital_index, &
                    & ket_orbital_index)*cached_shell_coefficients(coefficient_index)
                radius_squared_element = radius_squared_element + radius_squared_integrals(bra_orbital_index, &
                    & ket_orbital_index)*cached_shell_coefficients(coefficient_index)
                inverse_radius_element = inverse_radius_element + inverse_radius_integrals(bra_orbital_index, &
                    & ket_orbital_index)*cached_shell_coefficients(coefficient_index)
                inverse_radius_squared_element = inverse_radius_squared_element + &
                    & inverse_radius_squared_integrals(bra_orbital_index,ket_orbital_index)* &
                    & cached_shell_coefficients(coefficient_index)
                leading_nms_element = leading_nms_element + leading_nms_integrals(bra_orbital_index, &
                    & ket_orbital_index)*cached_shell_coefficients(coefficient_index)
            end do
            ! Contract this CSF-pair contribution with the mixing coefficients.

            do level_index = 1,active_level_count
                level_coefficient_offset = (level_index-1)*csf_count
                contact_density_contribution = csf_mixing_coefficients(column_csf_index+level_coefficient_offset)* &
                    & csf_mixing_coefficients(row_csf_index+level_coefficient_offset)* &
                    & contact_density_element
                level_density_profile_contribution(:) = csf_mixing_coefficients(column_csf_index+level_coefficient_offset)* &
                    & csf_mixing_coefficients(row_csf_index+ &
                    & level_coefficient_offset)*csf_pair_density_profile(:)
                total_nms_contribution = csf_mixing_coefficients(column_csf_index+level_coefficient_offset)* &
                    & csf_mixing_coefficients(row_csf_index+level_coefficient_offset)*total_nms_element
                radius_contribution = csf_mixing_coefficients(column_csf_index+level_coefficient_offset)* &
                    & csf_mixing_coefficients(row_csf_index+level_coefficient_offset)*radius_element
                radius_squared_contribution = csf_mixing_coefficients(column_csf_index+level_coefficient_offset)* &
                    & csf_mixing_coefficients(row_csf_index+level_coefficient_offset)*radius_squared_element
                inverse_radius_contribution = csf_mixing_coefficients(column_csf_index+level_coefficient_offset)* &
                    & csf_mixing_coefficients(row_csf_index+level_coefficient_offset)*inverse_radius_element
                inverse_radius_squared_contribution = csf_mixing_coefficients(column_csf_index+level_coefficient_offset)* &
                    & csf_mixing_coefficients(row_csf_index+level_coefficient_offset)* &
                    & inverse_radius_squared_element
                leading_nms_contribution = csf_mixing_coefficients(column_csf_index+level_coefficient_offset)* &
                    & csf_mixing_coefficients(row_csf_index+level_coefficient_offset)*leading_nms_element
                if (row_csf_index/=column_csf_index) then
                    contact_density_contribution = 2.0_real64 * contact_density_contribution
                    level_density_profile_contribution(:) = 2.0_real64 * level_density_profile_contribution(:)
                    total_nms_contribution = 2.0_real64 * total_nms_contribution
                    radius_contribution = 2.0_real64 * radius_contribution
                    radius_squared_contribution = 2.0_real64 * radius_squared_contribution
                    inverse_radius_contribution = 2.0_real64 * inverse_radius_contribution
                    inverse_radius_squared_contribution = 2.0_real64 * inverse_radius_squared_contribution
                    leading_nms_contribution = 2.0_real64 * leading_nms_contribution
                end if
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

        end do
        return
    end subroutine read_seltzer_field_shift_factors
end module read_seltzer_field_shift_factors_interface
