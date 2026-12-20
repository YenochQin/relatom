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
        use sms_contraction, only: sms_pair_weights, contract_sms_term
        use orbital_csf_basis, only: csf_count, orbital_count
        use angular_coefficient_buffer_state, only: angular_coefficient_count, angular_coefficient_labels, angular_coefficients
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

        ! Local declarations
        type(csf_progress_reporter) :: progress
        type(sms_pair_weights) :: pair
        real(real64) :: angular_coefficient
        integer :: coefficient_index,column_csf_index,row_csf_index, &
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
                    do coefficient_index = 1,angular_coefficient_count
                        angular_coefficient = angular_coefficients(coefficient_index)
                        if (abs (angular_coefficient) > matrix_element_screening_cutoff) then
                            if (angular_coefficient_labels(5,coefficient_index) == 1) then
                                orbital_a = angular_coefficient_labels(1,coefficient_index)
                                orbital_b = angular_coefficient_labels(2,coefficient_index)
                                orbital_c = angular_coefficient_labels(3,coefficient_index)
                                orbital_d = angular_coefficient_labels(4,coefficient_index)
                                call contract_sms_term(pair, column_csf_index, row_csf_index, angular_coefficient, &
                                    orbital_a, orbital_b, orbital_c, orbital_d, vinti_integrals, &
                                    recoil_corrected_vinti_integrals)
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
