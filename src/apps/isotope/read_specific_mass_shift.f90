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
        use sms_contraction, only: sms_pair_weights, contract_sms_term
        use orbital_csf_basis, only: csf_count
        use, intrinsic :: iso_fortran_env, only: real64
        implicit none (type, external)

        ! Arguments
        logical, intent(in), optional :: distributed
        real(real64), intent(in) :: vinti_integrals(max_orbitals, max_orbitals), &
            & recoil_corrected_vinti_integrals(max_orbitals, max_orbitals)

        ! Local declarations
        type(csf_progress_reporter) :: progress
        integer :: previous_reported_column
        type(sms_pair_weights) :: pair
        real(real64) :: angular_coefficient
        integer :: column_csf_index, row_csf_index, orbital_a, orbital_b, orbital_c, orbital_d

        previous_reported_column = 0
        do while (next_sms_term(two_body_cache_unit,column_csf_index,row_csf_index,angular_coefficient, &
            orbital_a,orbital_b,orbital_c,orbital_d))
            if (column_csf_index > previous_reported_column) then
                previous_reported_column = column_csf_index
                call progress%report("Isotope specific mass shift from cache", csf_index=column_csf_index, &
                    csf_count=csf_count, distributed=distributed)
            end if
            call contract_sms_term(pair, column_csf_index, row_csf_index, angular_coefficient, &
                orbital_a, orbital_b, orbital_c, orbital_d, vinti_integrals, recoil_corrected_vinti_integrals)
        end do
    end subroutine read_specific_mass_shift
end module read_specific_mass_shift_interface
