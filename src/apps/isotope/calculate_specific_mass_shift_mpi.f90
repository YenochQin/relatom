! Distribute the specific mass-shift matrix-element calculation across MPI ranks.
module calculate_specific_mass_shift_mpi_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: calculate_specific_mass_shift_mpi
contains

    ! Calculate local two-electron contributions for cyclically assigned CSF columns.
    subroutine calculate_specific_mass_shift_mpi(blocks,rows, &
        angular_cache_write_mode,vinti_integrals,recoil_corrected_vinti_integrals)
        ! Module dependencies
        use isotope_fixed_groups, only: next_column
        use csf_progress, only: csf_progress_reporter
        use isotope_direct_rows, only: direct_rows
        use isotope_pair_filter, only: two_body
        use isotope_direct_blocks, only: isotope_direct_block_view
        use, intrinsic :: iso_fortran_env, only: real64
        use grasp_parameters,    only: max_orbitals
        use debug_output_settings, only: matrix_element_screening_cutoff, angular_coefficient_debug_flag, &
            angular_debug_flags
        use sms_contraction, only: sms_pair_weights, contract_sms_term
        use orbital_csf_basis, only: csf_count
        use angular_coefficient_buffer_state, only: angular_coefficient_count, angular_coefficient_labels, angular_coefficients
        use mpi_state,            only: mpi_rank
        use angular_coefficient_buffer, only: manage_angular_coefficient_buffer
        use two_electron_angular_coefficients, only: screened_two_electron_angular_coefficients
        use closed_shell_mcp, only: calculate_closed_shell_mcp, calculate_rank_one_closed_shell_mcp
        implicit none (type, external)

        ! Arguments
        type(direct_rows), intent(inout) :: rows
        type(isotope_direct_block_view), intent(in) :: blocks
        real(real64), intent(in) :: vinti_integrals(max_orbitals, max_orbitals), &
            & recoil_corrected_vinti_integrals(max_orbitals, max_orbitals)
        integer, intent(in) :: angular_cache_write_mode

        ! Local declarations
        type(csf_progress_reporter) :: progress
        integer :: block, last_row, level_range(2)
        type(sms_pair_weights) :: pair
        logical :: full_rank_debug
        real(real64) :: angular_coefficient
        integer :: coefficient_index,column_csf_index,row_csf_index, &
            & include_closed_shell_terms, &
            & orbital_a, orbital_b, orbital_c, orbital_d

        full_rank_debug = angular_coefficient_debug_flag /= 0 .or. angular_debug_flags(2)
        include_closed_shell_terms = 1
        if (angular_cache_write_mode /= 0) error stop "Only the root serial path can save isotope caches"
        call manage_angular_coefficient_buffer (1)

        block = 1
        column_csf_index = 0
        do while (next_column(column_csf_index,csf_count))
            if (mpi_rank == 0) call progress%report("Isotope specific mass shift", csf_index=column_csf_index, &
                csf_count=csf_count, distributed=.true.)

            call blocks%column_bounds(column_csf_index, block, last_row, level_range)
            call rows%begin_column(column_csf_index, last_row, two_body, blocks%block_count == 0)
            do while (rows%next(row_csf_index))

                angular_coefficient_count = 0
                if (full_rank_debug) then
                    call screened_two_electron_angular_coefficients(column_csf_index, row_csf_index, &
                        calculate_closed_shell_mcp, include_closed_shell_terms, interaction_type=1)
                else
                    call screened_two_electron_angular_coefficients(column_csf_index, row_csf_index, &
                        calculate_rank_one_closed_shell_mcp, include_closed_shell_terms, interaction_type=1, output_rank=1)
                end if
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
                                recoil_corrected_vinti_integrals, level_range)
                        end if
                    end if
                end do
            end do
        end do

        call manage_angular_coefficient_buffer (3)
        return
    end subroutine calculate_specific_mass_shift_mpi
end module calculate_specific_mass_shift_mpi_interface
