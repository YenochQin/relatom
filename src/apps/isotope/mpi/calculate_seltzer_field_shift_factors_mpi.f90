! Distribute the Seltzer field-shift matrix-element calculation across MPI ranks.
module seltzer_field_shift_mpi
    implicit none (type, external)

    ! Module interface
    private
    public :: calculate_seltzer_field_shift_factors_mpi
contains

    ! Evaluate angular coefficients as needed for the assigned CSF columns.
    subroutine calculate_seltzer_field_shift_factors_mpi(blocks,rows,angular_cache_write_mode,contact_density_integrals, &
        total_nms_integrals,radius_integrals,radius_squared_integrals,inverse_radius_integrals, &
        inverse_radius_squared_integrals,leading_nms_integrals,orbital_density_profiles, &
            & nuclear_density_point_count)
        ! Module dependencies
        use isotope_fixed_groups, only: next_column
        use field_shift_contraction, only: contract_field_pair
        use csf_progress, only: csf_progress_reporter
        use isotope_direct_rows, only: direct_rows
        use isotope_pair_filter, only: one_body
        use isotope_direct_blocks, only: isotope_direct_block_view
        use, intrinsic :: iso_fortran_env, only: real64
        use grasp_parameters, only: max_orbitals
        use numeric_constants, only: matrix_element_screening_cutoff => property_cutoff
        use orbital_csf_basis, only: csf_count, max_orbitals, orbital_count
        use mpi_state,            only: mpi_rank
        use angular_coefficient_buffer, only: allocate_angular_buffer, release_angular_buffer
        use one_electron_scalar_coefficients, only: screened_one_electron_scalar_coefficients
        implicit none (type, external)

        ! Arguments
        type(direct_rows), intent(inout) :: rows
        type(isotope_direct_block_view), intent(in) :: blocks
        integer, intent(in) :: angular_cache_write_mode, nuclear_density_point_count
        real(real64), intent(in) :: contact_density_integrals(max_orbitals, max_orbitals), &
            & total_nms_integrals(max_orbitals, max_orbitals), &
            radius_integrals(max_orbitals, max_orbitals), radius_squared_integrals(max_orbitals, max_orbitals), &
            inverse_radius_integrals(max_orbitals, max_orbitals), inverse_radius_squared_integrals(max_orbitals, max_orbitals), &
            leading_nms_integrals(max_orbitals, max_orbitals)
        real(real64), intent(in) :: orbital_density_profiles(max_orbitals, max_orbitals, nuclear_density_point_count)

        ! Local declarations
        type(csf_progress_reporter) :: progress
        integer :: block, last_row, level_range(2)
        real(real64) :: shell_coefficients(max_orbitals)
        real(real64) :: csf_pair_density_profile(nuclear_density_point_count)
        real(real64) :: contact_density_element, total_nms_element, radius_element, radius_squared_element, &
            & inverse_radius_element,     &
            inverse_radius_squared_element, leading_nms_element
        integer :: column_csf_index, row_csf_index, bra_orbital_index, ket_orbital_index
        logical :: has_contributing_coefficient
        integer :: radial_index
        integer :: diagonal_orbital_index

        if (angular_cache_write_mode /= 0) error stop "Only the root serial path can save isotope caches"
        call allocate_angular_buffer()

        block = 1
        column_csf_index = 0
        do while (next_column(column_csf_index,csf_count))
            if (mpi_rank == 0) call progress%report("Isotope one-body factors (Seltzer)", csf_index=column_csf_index, &
                csf_count=csf_count, distributed=.true.)

            call blocks%column_bounds(column_csf_index, block, last_row, level_range)
            call rows%begin_column(column_csf_index, last_row, one_body, blocks%block_count == 0)
            do while (rows%next(row_csf_index))

                contact_density_element = 0.0_real64
                total_nms_element = 0.0_real64
                radius_element = 0.0_real64
                radius_squared_element = 0.0_real64
                inverse_radius_element = 0.0_real64
                inverse_radius_squared_element = 0.0_real64
                leading_nms_element = 0.0_real64
                csf_pair_density_profile(:) = 0.0_real64
                has_contributing_coefficient = .false.

                call screened_one_electron_scalar_coefficients(column_csf_index,row_csf_index,bra_orbital_index, &
                    & ket_orbital_index,shell_coefficients)
                if (bra_orbital_index /= 0) then
                    if (bra_orbital_index == ket_orbital_index) then
                        do diagonal_orbital_index = 1,orbital_count
                            if (abs (shell_coefficients(diagonal_orbital_index)) > matrix_element_screening_cutoff) then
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
                    else if (abs(shell_coefficients(1)) > matrix_element_screening_cutoff) then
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
                if (.not. has_contributing_coefficient) cycle
                call contract_field_pair(column_csf_index,row_csf_index,contact_density_element,total_nms_element, &
                    radius_element,radius_squared_element,inverse_radius_element,inverse_radius_squared_element, &
                    leading_nms_element, &
                    profile=csf_pair_density_profile, level_range=level_range)
            end do
        end do

        call release_angular_buffer()
        return
    end subroutine calculate_seltzer_field_shift_factors_mpi
end module seltzer_field_shift_mpi
