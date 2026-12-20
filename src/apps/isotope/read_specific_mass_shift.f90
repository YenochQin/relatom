module read_specific_mass_shift_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: read_specific_mass_shift
contains

    ! Read cached two-electron angular coefficients and combine them with the Vinti integrals.
    subroutine read_specific_mass_shift(vinti_integrals,recoil_corrected_vinti_integrals, distributed)
        ! Module dependencies
        use csf_progress, only: csf_progress_reporter
        use open_isotope_shift_angular_cache_interface, only: next_sms_term
        use calculation_file_units, only: two_body_cache_unit
        use grasp_parameters,    only: max_orbitals
        use selected_level_indices, only: active_level_count
        use isotope_shift_options, only: contact_density_by_level, total_nms_by_level, radius_by_level, &
            & radius_squared_by_level, inverse_radius_by_level, inverse_radius_squared_by_level, leading_nms_by_level, &
            & leading_sms_by_level, total_sms_by_level
        use orbital_csf_basis, only: csf_count, max_orbitals
        use eigenstate_expansions, only: csf_mixing_coefficients
        use angular_coefficient_buffer, only: manage_angular_coefficient_buffer
        use, intrinsic :: iso_fortran_env, only: real64
        implicit none (type, external)

        ! Arguments
        logical, intent(in), optional :: distributed
        real(real64), intent(in) :: vinti_integrals(max_orbitals, max_orbitals), &
            & recoil_corrected_vinti_integrals(max_orbitals, max_orbitals)

        ! Local constants

        ! Local declarations
        type(csf_progress_reporter) :: progress
        integer :: previous_reported_column
        real(real64) :: total_sms_contribution, leading_sms_contribution, angular_coefficient
        integer :: column_csf_index, row_csf_index, level_index, orbital_a, orbital_b, orbital_c, orbital_d, &
            & level_coefficient_offset

        call manage_angular_coefficient_buffer (1)

        previous_reported_column = 0
        do while (next_sms_term(two_body_cache_unit,column_csf_index,row_csf_index,angular_coefficient, &
            orbital_a,orbital_b,orbital_c,orbital_d))
            if (column_csf_index > previous_reported_column) then
                previous_reported_column = column_csf_index
                call progress%report("Isotope specific mass shift from cache", csf_index=column_csf_index, &
                    csf_count=csf_count, distributed=distributed)
            end if
            do level_index = 1,active_level_count
                level_coefficient_offset = (level_index-1)*csf_count
                leading_sms_contribution = - csf_mixing_coefficients(column_csf_index+level_coefficient_offset)* &
                    & csf_mixing_coefficients(row_csf_index+level_coefficient_offset) &
                    * angular_coefficient &
                    * vinti_integrals (orbital_a,orbital_c)*vinti_integrals(orbital_b,orbital_d)
                total_sms_contribution = - csf_mixing_coefficients(column_csf_index+level_coefficient_offset)* &
                    & csf_mixing_coefficients(row_csf_index+level_coefficient_offset) &
                    * angular_coefficient &
                    * ( recoil_corrected_vinti_integrals(orbital_a,orbital_c)*vinti_integrals(orbital_b, &
                        & orbital_d)                        &
                    + recoil_corrected_vinti_integrals(orbital_b,orbital_d)*vinti_integrals(orbital_a,orbital_c))/2.0_real64
                if (row_csf_index/=column_csf_index) then
                    total_sms_contribution = 2.0_real64 * total_sms_contribution
                    leading_sms_contribution = 2.0_real64 * leading_sms_contribution
                end if
                leading_sms_by_level(level_index) = leading_sms_by_level(level_index) + leading_sms_contribution
                total_sms_by_level(level_index) = total_sms_by_level(level_index) + total_sms_contribution
            end do

        end do
        call manage_angular_coefficient_buffer (3)
        return
    end subroutine read_specific_mass_shift
end module read_specific_mass_shift_interface
