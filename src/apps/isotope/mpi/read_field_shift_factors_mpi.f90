module read_field_shift_factors_mpi_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: read_field_shift_factors_mpi
contains

    ! Read the shared angular cache and contract only the CSF columns assigned to this rank.
    subroutine read_field_shift_factors_mpi(contact_density_integrals,total_nms_integrals,radius_integrals, &
        & radius_squared_integrals,inverse_radius_integrals,inverse_radius_squared_integrals,leading_nms_integrals)
        ! Module dependencies
        use isotope_fixed_groups, only: select_cached_column
        use field_shift_contraction, only: contract_field_pair
        use csf_progress, only: csf_progress_reporter
        use open_isotope_shift_angular_cache_interface, only: next_one_body_pair
        use open_isotope_shift_angular_cache_interface, only: one_body_cache_unit
        use, intrinsic :: iso_fortran_env, only: real64
        use grasp_parameters,    only: max_orbitals
        use orbital_csf_basis, only: csf_count, max_orbitals
        use mpi_state,            only: mpi_rank
        implicit none (type, external)

        ! Arguments
        real(real64), intent(in) :: contact_density_integrals(max_orbitals, max_orbitals), &
            & total_nms_integrals(max_orbitals, max_orbitals),  &
            radius_integrals(max_orbitals, max_orbitals), radius_squared_integrals(max_orbitals, max_orbitals), &
            inverse_radius_integrals(max_orbitals, max_orbitals), inverse_radius_squared_integrals(max_orbitals, max_orbitals),  &
            leading_nms_integrals(max_orbitals, max_orbitals)

        ! Local constants

        ! Local declarations
        type(csf_progress_reporter) :: progress
        integer :: previous_column
        logical :: owned
        integer :: bra_indices(max_orbitals), ket_indices(max_orbitals)
        real(real64) :: cached_shell_coefficients(max_orbitals)
        real(real64) :: contact_density_element, total_nms_element, radius_element, radius_squared_element, inverse_radius_element
        real(real64) :: inverse_radius_squared_element, leading_nms_element
        integer :: bra_orbital_index, ket_orbital_index, column_csf_index, row_csf_index, coefficient_index
        integer :: coefficient_count

        previous_column = 0
        owned = .false.
        do while (next_one_body_pair(one_body_cache_unit,column_csf_index,row_csf_index,coefficient_count, &
            cached_shell_coefficients,bra_indices,ket_indices))
            if (column_csf_index /= previous_column) then
                previous_column = column_csf_index
                owned = select_cached_column(column_csf_index)
                if (mpi_rank == 0) call progress%report( &
                    "Isotope one-body factors from cache", csf_index=column_csf_index, &
                    csf_count=csf_count, distributed=.true.)
            end if
            if (.not. owned) cycle
            contact_density_element = 0.0_real64
            total_nms_element = 0.0_real64
            radius_element = 0.0_real64
            radius_squared_element = 0.0_real64
            inverse_radius_element = 0.0_real64
            inverse_radius_squared_element = 0.0_real64
            leading_nms_element = 0.0_real64
            do coefficient_index= 1,coefficient_count
                bra_orbital_index = bra_indices(coefficient_index)
                ket_orbital_index = ket_indices(coefficient_index)
                contact_density_element = contact_density_element + contact_density_integrals(bra_orbital_index, &
                    & ket_orbital_index)*cached_shell_coefficients(coefficient_index)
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
            call contract_field_pair(column_csf_index,row_csf_index,contact_density_element,total_nms_element, &
                radius_element,radius_squared_element,inverse_radius_element,inverse_radius_squared_element, &
                leading_nms_element)
        end do

        return
    end subroutine read_field_shift_factors_mpi
end module read_field_shift_factors_mpi_interface
