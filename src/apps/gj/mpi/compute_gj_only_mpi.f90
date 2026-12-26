! Distribute the diagonal Landé-factor matrix elements and reduce the level sums across ranks.
module compute_gj_only_mpi_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: compute_gj_only_mpi
contains

    subroutine compute_gj_only_mpi(diagonal_magnetic_elements, diagonal_anomalous_elements)
        ! Module dependencies
        use csf_progress, only: csf_progress_reporter, report_csf_completion
        use, intrinsic :: iso_fortran_env, only: real64
        use grasp_parameters,   only: max_orbitals
        use eigenstate_expansions, only: csf_mixing_coefficients
        use first_order_csf_cutoffs, only: first_order_csf_cutoff, use_first_order_csf_perturbation
        use mpi_state,           only: mpi_rank, mpi_process_count
        use orbital_csf_basis,           only: csf_count, orbital_count
        use selected_level_indices,          only: active_level_count
        use csf_quantum_queries, only: csf_total_j_code

        ! Procedure interfaces
        use hyperfine_one_electron_element_interface, only: hyperfine_one_electron_element

        ! Module dependencies
        use one_electron_tensor_coefficients, only: calculate_one_electron_tensor_coefficients
        use weighted_radial_overlap, only: integrate_weighted_radial_overlap

        ! Procedure interfaces
        use hyperfine_radial_integral_interface, only: hyperfine_radial_integral

        ! Module dependencies
        use mpi_utilities, only: allreduce_mpi_real_sum
        implicit none (type, external)

        ! Arguments
        real(real64), intent(out) :: diagonal_magnetic_elements(active_level_count), diagonal_anomalous_elements(active_level_count)

        ! Local constants
        real(real64), parameter :: contribution_magnitude_cutoff = 1.0e-10_real64

        ! Local declarations
        type(csf_progress_reporter) :: progress
        integer :: table_bra_orbital_index, table_ket_orbital_index, operator_parity, column_csf_index, &
            & row_csf_index, &
                & column_two_j_plus_one, row_two_j_plus_one, &
            & csf_two_j_difference, bra_orbital_index, &
            & ket_orbital_index, &
            level_index, level_coefficient_offset
        integer :: diagonal_orbital_index
        real(real64) :: shell_coefficients(max_orbitals)
        real(real64) :: magnetic_radial_integrals(max_orbitals, max_orbitals), radial_overlap_integrals(max_orbitals, &
            & max_orbitals), &
            magnetic_angular_factors(max_orbitals, max_orbitals), anomalous_angular_factors(max_orbitals, max_orbitals)
        real(real64) :: unused_hyperfine_angular_factor, magnetic_angular_factor, anomalous_angular_factor, &
            & csf_magnetic_element, csf_anomalous_element, level_magnetic_contribution, &
            level_anomalous_contribution

        diagonal_magnetic_elements(:active_level_count) = 0.0_real64
        diagonal_anomalous_elements(:active_level_count) = 0.0_real64
        ! Precompute the radial integrals and angular factors required by
        ! the two one-body operators contributing to the Landé factor.
        do table_bra_orbital_index = 1, orbital_count
            do table_ket_orbital_index = 1, orbital_count
                magnetic_radial_integrals(table_bra_orbital_index, &
                & table_ket_orbital_index) = hyperfine_radial_integral(table_bra_orbital_index,table_ket_orbital_index,1)
                radial_overlap_integrals(table_bra_orbital_index,table_ket_orbital_index) = integrate_weighted_radial_overlap( &
                & table_bra_orbital_index,table_ket_orbital_index,0)
                call hyperfine_one_electron_element(table_bra_orbital_index, 1, table_ket_orbital_index, &
                    & unused_hyperfine_angular_factor, &
                    & magnetic_angular_factor, anomalous_angular_factor)
                magnetic_angular_factors(table_bra_orbital_index,table_ket_orbital_index) = magnetic_angular_factor
                anomalous_angular_factors(table_bra_orbital_index,table_ket_orbital_index) = anomalous_angular_factor
            end do
        end do
        operator_parity = 1
        ! Distribute the CSF columns cyclically across ranks.
        do column_csf_index = mpi_rank + 1, csf_count, mpi_process_count
            if (mpi_rank == 0) call progress%report("Landé g factors", csf_index=column_csf_index, &
                csf_count=csf_count, distributed=.true.)
            do row_csf_index = 1, csf_count
                if (use_first_order_csf_perturbation .and. column_csf_index>first_order_csf_cutoff .and. column_csf_index/= &
                & row_csf_index) cycle
                column_two_j_plus_one = csf_total_j_code(column_csf_index)
                row_two_j_plus_one = csf_total_j_code(row_csf_index)
                csf_two_j_difference = column_two_j_plus_one - row_two_j_plus_one
                if (.not.(csf_two_j_difference == 0 .and. row_csf_index >= column_csf_index)) cycle
                csf_magnetic_element = 0.0_real64
                csf_anomalous_element = 0.0_real64
                call calculate_one_electron_tensor_coefficients(1, operator_parity, column_csf_index, row_csf_index, &
                & bra_orbital_index, &
                    & ket_orbital_index, shell_coefficients)
                if (bra_orbital_index == 0) cycle
                if (bra_orbital_index == ket_orbital_index) then
                    do diagonal_orbital_index = 1, orbital_count
                        if (abs(shell_coefficients(diagonal_orbital_index)) <= contribution_magnitude_cutoff) cycle
                        csf_magnetic_element = csf_magnetic_element + &
                            & magnetic_angular_factors(diagonal_orbital_index,diagonal_orbital_index) &
                            & *magnetic_radial_integrals(diagonal_orbital_index, &
                            & diagonal_orbital_index)*shell_coefficients(diagonal_orbital_index)
                        csf_anomalous_element = csf_anomalous_element + &
                            & anomalous_angular_factors(diagonal_orbital_index,diagonal_orbital_index) &
                            & *radial_overlap_integrals(diagonal_orbital_index, &
                            & diagonal_orbital_index)*shell_coefficients(diagonal_orbital_index)
                    end do
                else
                    if (abs(shell_coefficients(1)) <= contribution_magnitude_cutoff) cycle
                    csf_magnetic_element = csf_magnetic_element + &
                        & magnetic_angular_factors(bra_orbital_index,ket_orbital_index) &
                            & *magnetic_radial_integrals(bra_orbital_index, &
                        & ket_orbital_index)*shell_coefficients(1)
                    csf_anomalous_element = csf_anomalous_element + &
                        & anomalous_angular_factors(bra_orbital_index,ket_orbital_index) &
                            & *radial_overlap_integrals(bra_orbital_index, &
                        & ket_orbital_index)*shell_coefficients(1)
                end if
                if (abs(csf_magnetic_element) <= contribution_magnitude_cutoff .and. &
                    & abs(csf_anomalous_element) <= contribution_magnitude_cutoff) cycle
                do level_index = 1, active_level_count
                    level_coefficient_offset = (level_index - 1)*csf_count
                    if (row_csf_index /= column_csf_index) then
                        level_magnetic_contribution = csf_magnetic_element*(csf_mixing_coefficients(column_csf_index + &
                            & level_coefficient_offset)*csf_mixing_coefficients(row_csf_index + level_coefficient_offset) + &
                            & csf_mixing_coefficients(row_csf_index &
                            + level_coefficient_offset)*csf_mixing_coefficients(column_csf_index + level_coefficient_offset))
                        level_anomalous_contribution = &
                            & csf_anomalous_element*(csf_mixing_coefficients(column_csf_index + &
                            & level_coefficient_offset)*csf_mixing_coefficients(row_csf_index + level_coefficient_offset) + &
                            & csf_mixing_coefficients(row_csf_index&
                            + level_coefficient_offset)*csf_mixing_coefficients(column_csf_index + level_coefficient_offset))
                    else
                        level_magnetic_contribution = csf_magnetic_element*csf_mixing_coefficients(column_csf_index + &
                            & level_coefficient_offset)*csf_mixing_coefficients(row_csf_index + level_coefficient_offset)
                        level_anomalous_contribution = &
                            & csf_anomalous_element*csf_mixing_coefficients(column_csf_index + &
                            & level_coefficient_offset)*csf_mixing_coefficients(row_csf_index + level_coefficient_offset)
                    end if
                    diagonal_magnetic_elements(level_index) = diagonal_magnetic_elements(level_index) + level_magnetic_contribution
                    diagonal_anomalous_elements(level_index) = diagonal_anomalous_elements(level_index) + &
                & level_anomalous_contribution
                end do
            end do
        end do
        call allreduce_mpi_real_sum(diagonal_magnetic_elements, active_level_count)
        call allreduce_mpi_real_sum(diagonal_anomalous_elements, active_level_count)
        if (mpi_rank == 0) call report_csf_completion("Landé g factors", csf_count)
        return
    end subroutine compute_gj_only_mpi
end module compute_gj_only_mpi_interface
