module read_specific_mass_shift_mpi_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: read_specific_mass_shift_mpi
contains

    ! Read the shared angular cache and contract only the CSF columns assigned to this rank.
    subroutine read_specific_mass_shift_mpi(vinti_integrals,recoil_corrected_vinti_integrals)
        ! Module dependencies
        use csf_progress, only: csf_progress_reporter
        use open_isotope_shift_angular_cache_interface, only: next_sms_term
        use calculation_file_units, only: two_body_cache_unit
        use, intrinsic :: iso_fortran_env, only: real64
        use grasp_parameters,    only: max_orbitals
        use selected_level_indices, only: active_level_count
        use isotope_shift_options, only: contact_density_by_level, total_nms_by_level, radius_by_level, &
            & radius_squared_by_level, inverse_radius_by_level, inverse_radius_squared_by_level, leading_nms_by_level, &
            & leading_sms_by_level, total_sms_by_level
        use orbital_csf_basis, only: csf_count, max_orbitals
        use eigenstate_expansions, only: csf_mixing_coefficients
        use mpi_state,            only: mpi_rank, mpi_process_count
        use angular_coefficient_buffer, only: manage_angular_coefficient_buffer
        implicit none (type, external)

        ! Arguments
        real(real64), intent(in) :: vinti_integrals(max_orbitals, max_orbitals), &
            & recoil_corrected_vinti_integrals(max_orbitals, max_orbitals)

        ! Local constants

        ! Local declarations
        type(csf_progress_reporter) :: progress
        integer :: previous_reported_column
        real(real64) :: weighted_mixing_product(active_level_count)
        real(real64) :: total_sms_contribution, leading_sms_contribution, angular_coefficient, leading_radial_product, &
            & recoil_radial_product,&
            csf_pair_weight, leading_sms_element, total_sms_element
        integer :: column_csf_index, row_csf_index, level_index, orbital_a, orbital_b, orbital_c, orbital_d, &
            & level_coefficient_offset
        logical :: rank_owns_record

        call manage_angular_coefficient_buffer (1)
        previous_reported_column = 0
        do while (next_sms_term(two_body_cache_unit,column_csf_index,row_csf_index,angular_coefficient, &
            orbital_a,orbital_b,orbital_c,orbital_d))
            if (mpi_rank == 0 .and. column_csf_index > previous_reported_column) then
                previous_reported_column = column_csf_index
                call progress%report("Isotope specific mass shift from cache", csf_index=column_csf_index, &
                    csf_count=csf_count, distributed=.true.)
            end if
            rank_owns_record = mod(column_csf_index-1, mpi_process_count) == mpi_rank
            if (rank_owns_record) then
                leading_radial_product = vinti_integrals(orbital_a,orbital_c) * vinti_integrals(orbital_b,orbital_d)
                recoil_radial_product = (recoil_corrected_vinti_integrals(orbital_a,orbital_c) * vinti_integrals(orbital_b, &
                    & orbital_d)                 &
                    + recoil_corrected_vinti_integrals(orbital_b,orbital_d) * vinti_integrals(orbital_a,orbital_c))/2.0_real64
                if (leading_radial_product == 0.0_real64 .and. recoil_radial_product == 0.0_real64) cycle
                leading_sms_element = -angular_coefficient * leading_radial_product
                total_sms_element = -angular_coefficient * recoil_radial_product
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
                do level_index = 1,active_level_count
                    leading_sms_contribution = weighted_mixing_product(level_index) * leading_sms_element
                    total_sms_contribution = weighted_mixing_product(level_index) * total_sms_element
                    leading_sms_by_level(level_index) = leading_sms_by_level(level_index) + leading_sms_contribution
                    total_sms_by_level(level_index) = total_sms_by_level(level_index) + total_sms_contribution
                end do
            end if
        end do
        call manage_angular_coefficient_buffer (3)
        return
    end subroutine read_specific_mass_shift_mpi
end module read_specific_mass_shift_mpi_interface
