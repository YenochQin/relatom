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
        use sms_contraction, only: sms_pair_weights, contract_sms_term
        use orbital_csf_basis, only: csf_count
        use mpi_state,            only: mpi_rank, mpi_process_count
        implicit none (type, external)

        ! Arguments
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
            if (mpi_rank == 0 .and. column_csf_index > previous_reported_column) then
                previous_reported_column = column_csf_index
                call progress%report("Isotope specific mass shift from cache", csf_index=column_csf_index, &
                    csf_count=csf_count, distributed=.true.)
            end if
            if (mod(column_csf_index-1, mpi_process_count) /= mpi_rank) cycle
            call contract_sms_term(pair, column_csf_index, row_csf_index, angular_coefficient, &
                orbital_a, orbital_b, orbital_c, orbital_d, vinti_integrals, recoil_corrected_vinti_integrals)
        end do
    end subroutine read_specific_mass_shift_mpi
end module read_specific_mass_shift_mpi_interface
