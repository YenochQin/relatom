module transition_csf_contraction
    implicit none (type, external)

    ! Module interface
    private
    public :: contract_transition_amplitudes
contains

    ! Contract one level pair's angular records and radial elements with both CI expansion vectors.
    ! Return signed Coulomb and Babushkin amplitudes for electric transitions or the primary magnetic amplitude.
    subroutine contract_transition_amplitudes &
        & (coulomb_or_magnetic_amplitude,babushkin_amplitude,initial_level_index,final_level_index)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64, output_unit
        use grasp_parameters,   only: orbital_index_radix
        use biorthogonal_orbital_sets, only: final_csf_count, initial_csf_count
        use debug_output_settings, only: matrix_element_screening_cutoff, rmcdhf_debug_flags
        use eigenstate_expansions, only: final_csf_mixing_coefficients, initial_csf_mixing_coefficients
        use angular_symmetry_labels, only: format_j_label, parity_labels
        use orbital_csf_basis, only: orbital_l, orbital_principal_n, orbital_symmetry_labels
        use transition_matrix_workspace, only: transition_multipole_rank, transition_multipole_type, &
            transition_angular_coefficients, transition_bra_csf_indices, transition_ket_csf_indices, &
            transition_integral_count, transition_integral_coefficient_offsets, packed_transition_integral_labels
        use selected_level_indices, only: final_level_indices, initial_level_indices
        use level_symmetry_metadata, only: final_level_parity_signs, initial_level_parity_signs, final_level_two_j_plus_one, &
            initial_level_two_j_plus_one

        ! Procedure interfaces
        use single_particle_transition_element_interface, only: single_particle_transition_element
        implicit none (type, external)

        ! Arguments
        real(real64), intent(out) :: coulomb_or_magnetic_amplitude, babushkin_amplitude
        integer, intent(in) :: initial_level_index, final_level_index

        ! Local constants
        real(real64), parameter :: eps = 1.0e-10_real64

        ! Local declarations
        integer :: initial_orbital_index, final_orbital_index, integral_index, first_coefficient_index, &
            last_coefficient_index, initial_parity_label_index, final_parity_label_index, &
            initial_csf_index, final_csf_index, coefficient_index
        real(real64) :: coulomb_single_particle_element, babushkin_single_particle_element, magnetic_single_particle_element, &
            & mixing_coefficient_product, angular_coefficient, magnetic_contribution
        character(:), allocatable :: initial_j_label, final_j_label
        character(len=4) :: initial_parity_label, final_parity_label
        character(*), parameter :: contribution_format = &
            "(2(i10,1x,es12.4e3),2(2x,i3,a2),1x,es15.6e3,/,12x,es15.6e3,1x,a,1x,es15.6e3)"

        coulomb_or_magnetic_amplitude = 0.0_real64
        babushkin_amplitude = 0.0_real64
        ! Prepare level labels for the optional contribution trace.
        initial_j_label = format_j_label(initial_level_two_j_plus_one(initial_level_index))
        final_j_label = format_j_label(final_level_two_j_plus_one(final_level_index))
        initial_parity_label_index = (initial_level_parity_signs(initial_level_index)+3)/2
        final_parity_label_index = (final_level_parity_signs(final_level_index)+3)/2
        initial_parity_label = parity_labels(initial_parity_label_index)
        final_parity_label = parity_labels(final_parity_label_index)

        if (rmcdhf_debug_flags(18)) then
            write (output_unit,'("Upper level ",i3,2a,10x," Lower level",i3,2a)') &
                final_level_indices(final_level_index), final_j_label, final_parity_label, &
                    initial_level_indices(initial_level_index), &
                initial_j_label, initial_parity_label
            write (output_unit, "(2(a10,1x,a12),2a7,a16)") "i", "Coeff.(i)", "f", "Coeff.(f)", &
                "Orb(i)", "Orb(f)", "MCT coeff."
            write (output_unit, "(12x,a15,3x,a15)") "Radial Factor", "Contribution"
        end if
        do integral_index = 1,transition_integral_count
            initial_orbital_index = packed_transition_integral_labels(integral_index)
            final_orbital_index = mod (initial_orbital_index,orbital_index_radix)
            initial_orbital_index = initial_orbital_index/orbital_index_radix
            ! Convert the counts of preceding coefficients to inclusive Fortran array slices.
            first_coefficient_index = transition_integral_coefficient_offsets(integral_index)+1
            last_coefficient_index = transition_integral_coefficient_offsets(integral_index+1)
            if (first_coefficient_index > last_coefficient_index) cycle
            if (mod(orbital_l(initial_orbital_index)+orbital_l(final_orbital_index)+transition_multipole_type+ &
                transition_multipole_rank,2) /= 0) cycle
            call single_particle_transition_element &
                & (initial_orbital_index,final_orbital_index,coulomb_single_particle_element, &
                    babushkin_single_particle_element,magnetic_single_particle_element)
            do coefficient_index = first_coefficient_index,last_coefficient_index
                initial_csf_index = transition_bra_csf_indices(coefficient_index)
                final_csf_index = transition_ket_csf_indices(coefficient_index)
                if (initial_csf_index > initial_csf_count .or. final_csf_index > final_csf_count) cycle
                ! Angular records store bra and ket indices relative to their own blocks.
                mixing_coefficient_product &
                    & =initial_csf_mixing_coefficients(initial_csf_index+(initial_level_index-1)*initial_csf_count)* &
                    final_csf_mixing_coefficients(final_csf_index+(final_level_index-1)*final_csf_count)
                angular_coefficient = transition_angular_coefficients(coefficient_index)
                if (abs(mixing_coefficient_product) > eps) then
                    if (transition_multipole_type == 0) then
                        coulomb_or_magnetic_amplitude = &
                            & coulomb_or_magnetic_amplitude+coulomb_single_particle_element*angular_coefficient* &
                                mixing_coefficient_product
                        babushkin_amplitude = babushkin_amplitude+babushkin_single_particle_element*angular_coefficient* &
                            mixing_coefficient_product
                        if (rmcdhf_debug_flags(18) .and. &
                            & (dabs(coulomb_single_particle_element*angular_coefficient*mixing_coefficient_product)          &
                            .gt. matrix_element_screening_cutoff)) then
                            write (output_unit, contribution_format) &
                                initial_csf_index, initial_csf_mixing_coefficients(initial_csf_index+(initial_level_index-1)* &
                                    initial_csf_count), &
                                final_csf_index, final_csf_mixing_coefficients(final_csf_index+ &
                                    (final_level_index-1)*final_csf_count),     &
                                orbital_principal_n(initial_orbital_index),orbital_symmetry_labels(initial_orbital_index), &
                                    orbital_principal_n(final_orbital_index), &
                                & orbital_symmetry_labels(final_orbital_index),angular_coefficient, &
                                    coulomb_single_particle_element,"C", &
                                coulomb_single_particle_element*angular_coefficient*mixing_coefficient_product
                            write(output_unit,'(12x,es15.6e3,1x,1a,1x,es15.6e3)') &
                                & babushkin_single_particle_element,"B", &
                                babushkin_single_particle_element*angular_coefficient*mixing_coefficient_product
                        end if
                    else
                        magnetic_contribution=magnetic_single_particle_element*angular_coefficient*mixing_coefficient_product
                        coulomb_or_magnetic_amplitude = &
                            & coulomb_or_magnetic_amplitude+magnetic_single_particle_element*angular_coefficient* &
                                mixing_coefficient_product
                        if (rmcdhf_debug_flags(18) .and. (abs(magnetic_contribution) > matrix_element_screening_cutoff)) then
                            write (output_unit, contribution_format) &
                                initial_csf_index, initial_csf_mixing_coefficients(initial_csf_index+(initial_level_index-1)* &
                                    initial_csf_count), &
                                final_csf_index, final_csf_mixing_coefficients(final_csf_index+ &
                                    (final_level_index-1)*final_csf_count),     &
                                orbital_principal_n(initial_orbital_index),orbital_symmetry_labels(initial_orbital_index), &
                                    orbital_principal_n(final_orbital_index), &
                                & orbital_symmetry_labels(final_orbital_index),angular_coefficient, &
                                    magnetic_single_particle_element," ", &
                                magnetic_contribution
                        end if
                    end if
                end if
            end do
        end do
    end subroutine contract_transition_amplitudes
end module transition_csf_contraction
