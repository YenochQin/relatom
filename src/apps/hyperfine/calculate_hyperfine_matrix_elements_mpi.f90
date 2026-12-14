! Distribute hyperfine and magnetic matrix-element evaluation across MPI ranks.
module calculate_hyperfine_matrix_elements_mpi_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: calculate_hyperfine_matrix_elements_mpi
contains

    ! Distribute CSF columns cyclically and reduce the accumulated matrix elements before writing on rank 0.
    subroutine calculate_hyperfine_matrix_elements_mpi
        ! Module dependencies
        use csf_progress, only: csf_progress_reporter, report_csf_completion
        use calculation_file_units, only: hyperfine_output_unit, summary_output_unit
        use, intrinsic :: iso_fortran_env, only: real64, error_unit
        use grasp_parameters,   only: max_orbitals
        use hamiltonian_correction_flags, only: use_first_order_csf_perturbation
        use atomic_calculation_state, only: vacuum_speed_of_light_au
        use hyperfine_nuclear_factors, only: calculate_nuclear_factors
        use eigenstate_expansions, only: csf_mixing_coefficients
        use first_order_csf_cutoffs, only: first_order_csf_cutoff
        use angular_symmetry_labels, only: format_j_label, parity_labels
        use mpi_state,           only: mpi_rank, mpi_process_count, mpi_comm_world
        use isotope_properties, only: nuclear_spin
        use orbital_csf_basis, only: csf_count, max_orbitals, orbital_count
        use selected_level_indices, only: active_level_indices, active_level_count
        use level_symmetry_metadata, only: level_parity_signs, level_two_j_plus_one

        ! Procedure interfaces
        use hyperfine_radial_integral_interface, only: hyperfine_radial_integral

        ! Module dependencies
        use weighted_radial_overlap, only: integrate_weighted_radial_overlap

        ! Procedure interfaces
        use hyperfine_one_electron_element_interface, only: hyperfine_one_electron_element

        ! Module dependencies
        use csf_quantum_queries, only: csf_occupation, csf_parity_code, csf_total_j_code
        use angular_momentum_triangle, only: satisfies_angular_triangle
        use one_electron_tensor_coefficients, only: calculate_one_electron_tensor_coefficients
        use racah_coefficients_scott_fischer, only: scott_fischer_racah_coefficient
        use mpi_f08, only: mpi_count_kind
        use mpi_element_counts, only: checked_mpi_count
        use mpi_utilities, only: reduce_mpi_real_sum_to_root
        implicit none (type, external)

        ! Local constants
        real(real64), parameter :: contribution_magnitude_cutoff = 1.0e-10_real64

        ! Local declarations
        integer :: storage_status
        type(csf_progress_reporter) :: progress
        integer :: level_pair_count, hyperfine_reduction_count
        integer :: lowest_two_f, highest_two_f, two_f, table_bra_orbital_index, table_ket_orbital_index, tensor_rank, &
            & operator_parity, &
                & column_csf_index, row_csf_index, column_two_j_plus_one, &
            & row_two_j_plus_one&
            , csf_two_j_difference, bra_orbital_index, ket_orbital_index, first_level_index, second_level_index, &
                & first_level_coefficient_offset, second_level_coefficient_offset, second_report_level, first_report_level, &
                    & two_nuclear_spin, &
                & first_level_two_j_plus_one, second_level_two_j_plus_one, first_recoupling_level, second_recoupling_level, &
                & first_level_two_j, second_level_two_j, wrote_matrix_heading, &
            column_orbital_occupation, row_orbital_occupation, differing_occupation_count, column_extra_electron_orbital, &
                & row_extra_electron_orbital
        integer :: occupation_orbital_index
        integer :: diagonal_orbital_index
        real(real64) :: shell_coefficients(max_orbitals)
        real(real64) :: hyperfine_radial_integrals(2, max_orbitals, max_orbitals), hyperfine_angular_factors(2, max_orbitals, &
                & max_orbitals), &
            hyperfine_orbital_elements(2, max_orbitals, max_orbitals)
        real(real64) :: magnetic_radial_integrals(max_orbitals, max_orbitals), radial_overlap_integrals(max_orbitals, &
            & max_orbitals), &
            magnetic_angular_factors(max_orbitals, max_orbitals), anomalous_angular_factors(max_orbitals, max_orbitals), &
            magnetic_orbital_elements(max_orbitals, max_orbitals), anomalous_orbital_elements(max_orbitals, max_orbitals)
        ! Matrix-element accumulators
        real(real64), pointer :: reduced_hyperfine_elements(:, :)
        real(real64), pointer :: reduced_magnetic_elements(:), reduced_anomalous_elements(:)
        real(real64) ::  hyperfine_angular_factor, magnetic_angular_factor, anomalous_angular_factor, &
                & hyperfine_csf_matrix_element,  &
            & csf_magnetic_element, csf_anomalous_element,&
            level_pair_hyperfine_contribution, level_pair_magnetic_contribution, level_pair_anomalous_contribution, &
                & magnetic_dipole_mhz_scale, electric_quadrupole_mhz_scale, electronic_j, &
            inverse_angular_momentum_norm, dipole_same_j_scale, dipole_delta_j_one_scale, quadrupole_same_j_scale, &
                & quadrupole_delta_j_one_scale, quadrupole_delta_j_two_scale, lande_g, lande_g_correction, reduced_nuclear_dipole, &
            reduced_nuclear_quadrupole, recoupling_phase, recoupling_prefactor, dipole_racah_coefficient, &
                & quadrupole_racah_coefficient, dipole_element_hartree, quadrupole_element_hartree, &
                & first_level_column_amplitude, first_level_row_amplitude,&
            second_level_column_amplitude, second_level_row_amplitude
        level_pair_count = checked_mpi_count(int(active_level_count,mpi_count_kind)*active_level_count, "HYPERFINE level pairs")
        hyperfine_reduction_count = checked_mpi_count(5_mpi_count_kind*level_pair_count, "HYPERFINE matrix reduction")
        ! Allocate storage for local arrays
        allocate(reduced_hyperfine_elements(5, level_pair_count), stat=storage_status)
        if (storage_status /= 0) error stop "calculate_hyperfine_matrix_elements_mpi: cannot allocate reduced_hyperfine_elements"
        allocate(reduced_magnetic_elements(level_pair_count), stat=storage_status)
        if (storage_status /= 0) error stop "calculate_hyperfine_matrix_elements_mpi: cannot allocate reduced_magnetic_elements"
        allocate(reduced_anomalous_elements(level_pair_count), stat=storage_status)
        if (storage_status /= 0) error stop "calculate_hyperfine_matrix_elements_mpi: cannot allocate reduced_anomalous_elements"
        ! Initialise
        reduced_hyperfine_elements(:,:level_pair_count) = 0.0_real64
        reduced_magnetic_elements(:level_pair_count) = 0.0_real64
        reduced_anomalous_elements(:level_pair_count) = 0.0_real64
        magnetic_orbital_elements(:,:) = 0.0_real64
        anomalous_orbital_elements(:,:) = 0.0_real64

        ! Calculate and save the radial integrals and angular
        ! matrix elements for the two multipolarities
        do tensor_rank = 1, 2
            do table_bra_orbital_index = 1, orbital_count
                do table_ket_orbital_index = 1, orbital_count
                    if (tensor_rank == 1) then
                        hyperfine_radial_integrals(tensor_rank,table_bra_orbital_index, &
                & table_ket_orbital_index) = hyperfine_radial_integral(table_bra_orbital_index,table_ket_orbital_index,-2)
                        magnetic_radial_integrals(table_bra_orbital_index, &
                & table_ket_orbital_index) = hyperfine_radial_integral(table_bra_orbital_index,table_ket_orbital_index,1)
                    else
                        hyperfine_radial_integrals(tensor_rank,table_bra_orbital_index, &
                & table_ket_orbital_index) = integrate_weighted_radial_overlap(table_bra_orbital_index,table_ket_orbital_index,-3)
                        radial_overlap_integrals(table_bra_orbital_index, &
                & table_ket_orbital_index) = integrate_weighted_radial_overlap(table_bra_orbital_index,table_ket_orbital_index,0)
                    end if
                    call hyperfine_one_electron_element (table_bra_orbital_index, tensor_rank, table_ket_orbital_index, &
                & hyperfine_angular_factor, magnetic_angular_factor, &
                        & anomalous_angular_factor)
                    hyperfine_angular_factors(tensor_rank,table_bra_orbital_index,table_ket_orbital_index) = &
                        & hyperfine_angular_factor
                    hyperfine_orbital_elements(tensor_rank,table_bra_orbital_index,table_ket_orbital_index) = &
                        & hyperfine_angular_factor* &
                & hyperfine_radial_integrals(tensor_rank,table_bra_orbital_index,table_ket_orbital_index)
                    if (tensor_rank /= 1) cycle
                    magnetic_angular_factors(table_bra_orbital_index,table_ket_orbital_index) = magnetic_angular_factor
                    anomalous_angular_factors(table_bra_orbital_index,table_ket_orbital_index) = anomalous_angular_factor
                end do
            end do
        end do
        do table_bra_orbital_index = 1, orbital_count
            do table_ket_orbital_index = 1, orbital_count
                magnetic_orbital_elements(table_bra_orbital_index,table_ket_orbital_index) = magnetic_angular_factors( &
                & table_bra_orbital_index,table_ket_orbital_index) &
                                    & *magnetic_radial_integrals(table_bra_orbital_index,table_ket_orbital_index)
                anomalous_orbital_elements(table_bra_orbital_index,table_ket_orbital_index) = &
                    & anomalous_angular_factors(table_bra_orbital_index,table_ket_orbital_index) &
                                    & *radial_overlap_integrals(table_bra_orbital_index,table_ket_orbital_index)
            end do
        end do
        ! Set the parity of the one-body operators
        operator_parity = 1
        ! Contract the electronic hyperfine operators over CSF pairs.
        do column_csf_index = mpi_rank + 1, csf_count, mpi_process_count
            if (mpi_rank == 0) call progress%report("Hyperfine matrix elements", csf_index=column_csf_index, &
                csf_count=csf_count, distributed=.true.)
            column_two_j_plus_one = csf_total_j_code(column_csf_index)
            do row_csf_index = 1, csf_count
                ! In first-order mode, columns above the CSF cutoff contribute only on the diagonal.
                if (use_first_order_csf_perturbation .and. column_csf_index>first_order_csf_cutoff .and. column_csf_index/= &
                & row_csf_index) cycle
                row_two_j_plus_one = csf_total_j_code(row_csf_index)
                csf_two_j_difference = column_two_j_plus_one - row_two_j_plus_one
                ! Loop over the multipolarities
                do tensor_rank = 1, 2
                    ! Initialise the accumulator
                    hyperfine_csf_matrix_element = 0.0_real64
                    csf_magnetic_element = 0.0_real64
                    csf_anomalous_element = 0.0_real64
                    ! Use one triangle for same-J CSF pairs. Both ranks admit a difference of one in J.
                    ! A difference of two in J occurs only for the rank-2 tensor.
                    if (.not.(csf_two_j_difference==0 .and. row_csf_index>=column_csf_index .or. csf_two_j_difference==2 .or. &
                & csf_two_j_difference==4&
                        .and. tensor_rank==2)) cycle
                    if (satisfies_angular_triangle(column_two_j_plus_one, row_two_j_plus_one, 2*tensor_rank + 1) == 0) then
                        cycle
                    end if
                    if (operator_parity /= 0 .and. csf_parity_code(column_csf_index)*csf_parity_code(row_csf_index)* &
                & operator_parity /= 1) then
                        cycle
                    end if
                    differing_occupation_count = 0
                    column_extra_electron_orbital = 0
                    row_extra_electron_orbital = 0
                    do occupation_orbital_index = 1, orbital_count
                        column_orbital_occupation = csf_occupation(occupation_orbital_index,column_csf_index)
                        row_orbital_occupation = csf_occupation(occupation_orbital_index,row_csf_index)
                        if (column_orbital_occupation == row_orbital_occupation) cycle
                        differing_occupation_count = differing_occupation_count + 1
                        if (differing_occupation_count > 2) exit
                        if (iabs(column_orbital_occupation - row_orbital_occupation) > 1) then
                            differing_occupation_count = 3
                            exit
                        end if
                        if (column_orbital_occupation > row_orbital_occupation) then
                            column_extra_electron_orbital = occupation_orbital_index
                        else
                            row_extra_electron_orbital = occupation_orbital_index
                        end if
                    end do
                    if (differing_occupation_count /= 0 .and. differing_occupation_count /= 2) then
                        cycle
                    end if
                    if (differing_occupation_count == 2) then
                        if (abs(hyperfine_orbital_elements(tensor_rank,column_extra_electron_orbital, &
                & row_extra_electron_orbital)) <= contribution_magnitude_cutoff) then
                            if (.not.(tensor_rank == 1 .and. csf_two_j_difference == 0 .and. &
                                (abs(magnetic_orbital_elements(column_extra_electron_orbital, &
                & row_extra_electron_orbital)) > contribution_magnitude_cutoff .or. &
                                abs(anomalous_orbital_elements(column_extra_electron_orbital, &
                & row_extra_electron_orbital)) > contribution_magnitude_cutoff))) then
                                cycle
                            end if
                        end if
                    end if
                    call calculate_one_electron_tensor_coefficients(tensor_rank,operator_parity,column_csf_index,row_csf_index, &
                & bra_orbital_index, &
                        & ket_orbital_index,shell_coefficients)
                    !    Accumulate the contribution from the one-body operators;
                    if (bra_orbital_index /= 0) then
                        if (bra_orbital_index == ket_orbital_index) then
                            if (tensor_rank/=1 .or. csf_two_j_difference/=0) then
                                do diagonal_orbital_index = 1, orbital_count
                                    if (abs(shell_coefficients(diagonal_orbital_index)) <= contribution_magnitude_cutoff) cycle
                                    if (abs(hyperfine_orbital_elements(tensor_rank,diagonal_orbital_index, &
                & diagonal_orbital_index)) <= contribution_magnitude_cutoff) cycle
                                    hyperfine_csf_matrix_element = hyperfine_csf_matrix_element + &
                & hyperfine_orbital_elements(tensor_rank,diagonal_orbital_index, &
                    & diagonal_orbital_index)*shell_coefficients(diagonal_orbital_index)
                                    cycle
                                end do
                            else
                                do diagonal_orbital_index = 1, orbital_count
                                    if (abs(shell_coefficients(diagonal_orbital_index)) <= contribution_magnitude_cutoff) cycle
                                    if (abs(hyperfine_orbital_elements(tensor_rank,diagonal_orbital_index, &
                & diagonal_orbital_index)) <= contribution_magnitude_cutoff .and. &
                                        abs(magnetic_orbital_elements(diagonal_orbital_index,diagonal_orbital_index)) <= &
                                            & contribution_magnitude_cutoff .and. &
                                        abs(anomalous_orbital_elements(diagonal_orbital_index,diagonal_orbital_index)) <= &
                                            & contribution_magnitude_cutoff) cycle
                                    hyperfine_csf_matrix_element = hyperfine_csf_matrix_element + &
                & hyperfine_orbital_elements(tensor_rank,diagonal_orbital_index, &
                    & diagonal_orbital_index)*shell_coefficients(diagonal_orbital_index)
                                    csf_magnetic_element = csf_magnetic_element + &
                & magnetic_orbital_elements(diagonal_orbital_index, &
                    & diagonal_orbital_index)*shell_coefficients(diagonal_orbital_index)
                                    csf_anomalous_element = csf_anomalous_element + &
                                & anomalous_orbital_elements(diagonal_orbital_index,diagonal_orbital_index)* &
                & shell_coefficients(diagonal_orbital_index)
                                end do
                            end if
                        else
                            if (abs(shell_coefficients(1)) > contribution_magnitude_cutoff) then
                                hyperfine_csf_matrix_element = hyperfine_csf_matrix_element + &
                & hyperfine_orbital_elements(tensor_rank,bra_orbital_index,ket_orbital_index)*shell_coefficients(1)
                                if (tensor_rank==1 .and. csf_two_j_difference==0) then
                                    csf_magnetic_element = csf_magnetic_element + &
                                & magnetic_orbital_elements(bra_orbital_index,ket_orbital_index)*shell_coefficients(1)
                                    csf_anomalous_element = csf_anomalous_element + &
                                & anomalous_orbital_elements(bra_orbital_index,ket_orbital_index)*shell_coefficients(1)
                                end if
                            end if
                        end if
                    end if
                    ! Multiply with the configuration expansion coefficients and add the
                    ! contributions from the matrix elements to obtain total contributions
                    if (abs(hyperfine_csf_matrix_element) <= contribution_magnitude_cutoff .and. &
                        & abs(csf_magnetic_element) <= contribution_magnitude_cutoff .and. &
                        abs(csf_anomalous_element) <= contribution_magnitude_cutoff) then
                        cycle
                    end if
                    do first_level_index = 1, active_level_count
                        first_level_coefficient_offset = (first_level_index - 1)*csf_count
                        first_level_column_amplitude = csf_mixing_coefficients(column_csf_index + first_level_coefficient_offset)
                        first_level_row_amplitude = csf_mixing_coefficients(row_csf_index + first_level_coefficient_offset)
                        do second_level_index = 1, active_level_count
                            second_level_coefficient_offset = (second_level_index - 1)*csf_count
                            second_level_column_amplitude = csf_mixing_coefficients(column_csf_index + &
                                & second_level_coefficient_offset)
                            second_level_row_amplitude = csf_mixing_coefficients(row_csf_index + second_level_coefficient_offset)
                            if (csf_two_j_difference==0 .and. row_csf_index/=column_csf_index) then
                                level_pair_hyperfine_contribution = hyperfine_csf_matrix_element*(first_level_column_amplitude* &
                & second_level_row_amplitude + first_level_row_amplitude*second_level_column_amplitude)
                                level_pair_magnetic_contribution = csf_magnetic_element*(first_level_column_amplitude* &
                & second_level_row_amplitude + first_level_row_amplitude*second_level_column_amplitude)
                                level_pair_anomalous_contribution = csf_anomalous_element* &
                & (first_level_column_amplitude*second_level_row_amplitude + &
                                & first_level_row_amplitude*second_level_column_amplitude)
                            else
                                level_pair_hyperfine_contribution = hyperfine_csf_matrix_element*first_level_column_amplitude* &
                & second_level_row_amplitude
                                level_pair_magnetic_contribution = csf_magnetic_element*first_level_column_amplitude* &
                & second_level_row_amplitude
                                level_pair_anomalous_contribution = csf_anomalous_element* &
                & first_level_column_amplitude*second_level_row_amplitude
                            end if
                            ! Magnetic dipole and the two operators of the g_j factor
                            if (tensor_rank == 1) then
                                if (csf_two_j_difference == 0) then
                                    reduced_hyperfine_elements(1,active_level_count*(first_level_index-1)+ &
                & second_level_index) = reduced_hyperfine_elements(1,active_level_count*(first_level_index-1)+ &
                & second_level_index) + level_pair_hyperfine_contribution
                                    reduced_magnetic_elements(active_level_count*(first_level_index-1)+ &
                & second_level_index) = reduced_magnetic_elements(active_level_count*(first_level_index-1)+second_level_index) + &
                & level_pair_magnetic_contribution
                                    reduced_anomalous_elements(active_level_count*(first_level_index-1)+ &
                & second_level_index) = reduced_anomalous_elements(active_level_count*(first_level_index-1)+ &
                & second_level_index) + &
                                        level_pair_anomalous_contribution
                                else if (column_two_j_plus_one - row_two_j_plus_one == 2) then
                                    reduced_hyperfine_elements(2,active_level_count*(first_level_index-1)+ &
                & second_level_index) = reduced_hyperfine_elements(2,active_level_count*(first_level_index-1)+ &
                & second_level_index) + level_pair_hyperfine_contribution
                                end if
                            ! Electric quadrupole
                            else if (tensor_rank == 2) then
                                select case (csf_two_j_difference)
                                case (0)
                                    reduced_hyperfine_elements(3,active_level_count*(first_level_index-1)+ &
                & second_level_index) = reduced_hyperfine_elements(3,active_level_count*(first_level_index-1)+ &
                & second_level_index) + level_pair_hyperfine_contribution
                                case (2)
                                    reduced_hyperfine_elements(4,active_level_count*(first_level_index-1)+ &
                & second_level_index) = reduced_hyperfine_elements(4,active_level_count*(first_level_index-1)+ &
                & second_level_index) + level_pair_hyperfine_contribution
                                case (4)
                                    reduced_hyperfine_elements(5,active_level_count*(first_level_index-1)+ &
                & second_level_index) = reduced_hyperfine_elements(5,active_level_count*(first_level_index-1)+ &
                & second_level_index) + level_pair_hyperfine_contribution
                                end select
                            end if
                        end do
                    end do
                end do
            end do
        end do
        call reduce_mpi_real_sum_to_root(reduced_hyperfine_elements(:,:), hyperfine_reduction_count)
        call reduce_mpi_real_sum_to_root(reduced_magnetic_elements(:), level_pair_count)
        call reduce_mpi_real_sum_to_root(reduced_anomalous_elements(:), level_pair_count)
        if (mpi_rank == 0) then
            call report_csf_completion("Hyperfine matrix elements", csf_count)
            call calculate_nuclear_factors(magnetic_dipole_mhz_scale, electric_quadrupole_mhz_scale, &
                reduced_nuclear_dipole, reduced_nuclear_quadrupole)
            ! Output the hyperfine interaction constants
            write (summary_output_unit, '(/,/," Interaction constants:"/,/," Level1  J Parity  Level2  J Parity",8x,"A (MHz)",13x,&
                &"B (MHz)"/)')
            write (hyperfine_output_unit, '(/,/," Interaction constants:"/,/," Level1  J Parity ",8x,"A (MHz)",13x,"B (MHz)",13x,&
                &"g_J",14x,&
                &"delta g_J",11x,"total g_J"/)')
            do first_report_level = 1, active_level_count
                do second_report_level = 1, active_level_count
                    first_level_two_j_plus_one = level_two_j_plus_one(first_report_level)
                    second_level_two_j_plus_one = level_two_j_plus_one(second_report_level)
                    if (.not.(first_level_two_j_plus_one==second_level_two_j_plus_one .and. second_level_two_j_plus_one>1 .or. &
                & first_level_two_j_plus_one>second_level_two_j_plus_one)) cycle
                    electronic_j = 0.5_real64*real(first_level_two_j_plus_one - 1, kind=real64)
                    inverse_angular_momentum_norm = sqrt(1.0_real64/(electronic_j*(electronic_j + 1.0_real64)))

                    dipole_same_j_scale = magnetic_dipole_mhz_scale*inverse_angular_momentum_norm

                    if (first_level_two_j_plus_one == 2) then
                        dipole_delta_j_one_scale = 0.0_real64
                    else
                        dipole_delta_j_one_scale = magnetic_dipole_mhz_scale*sqrt(1.0_real64/(electronic_j*(2.0_real64* &
                & electronic_j - 1.0_real64)))
                    end if
                    quadrupole_same_j_scale = electric_quadrupole_mhz_scale*sqrt((electronic_j*(2.0_real64*electronic_j - &
                & 1.0_real64))/((electronic_j + 1.0_real64)*(2.0_real64*&
                        electronic_j + 3.0_real64)))
                    if (first_level_two_j_plus_one == 2) then
                        quadrupole_delta_j_one_scale = 0.0_real64
                    else
                        quadrupole_delta_j_one_scale = 0.25_real64*electric_quadrupole_mhz_scale*sqrt((electronic_j* &
                & (electronic_j - 1.0_real64))/((electronic_j + 1.0_real64)*(&
                            2.0_real64*electronic_j - 1.0_real64)))
                    end if
                    if (first_level_two_j_plus_one == 4) then
                        quadrupole_delta_j_two_scale = 0.0_real64
                    else
                        quadrupole_delta_j_two_scale = 0.125_real64*electric_quadrupole_mhz_scale*sqrt((electronic_j* &
                & (electronic_j - 1.0_real64)*(2.0_real64*electronic_j - 1.0_real64&
                            ))/(2.0_real64*electronic_j - 3.0_real64))
                    end if
                    ! Diagonal (J,J) A and B factors
                    select case (first_level_two_j_plus_one - second_level_two_j_plus_one)
                    case (0)
                        if (first_report_level <= second_report_level) then

                            write (summary_output_unit, '(1x,1i3,5x,2a,2x,1i3,5x,2a,2es20.10e3)') active_level_indices( &
                & first_report_level), &
                                & format_j_label(first_level_two_j_plus_one), &
                                parity_labels((level_parity_signs(first_report_level)+3)/2), &
                                active_level_indices(second_report_level), format_j_label(second_level_two_j_plus_one), &
                                    parity_labels((level_parity_signs(second_report_level)+3)/2), dipole_same_j_scale* &
                & reduced_hyperfine_elements(1,&
                                active_level_count*(first_report_level-1)+second_report_level), quadrupole_same_j_scale* &
                & reduced_hyperfine_elements(3,active_level_count*(first_report_level-1)+second_report_level)
                            ! Output diagonal hfs and g_j factors to file <name>.hyperfine or <name>.cihyperfine
                            if (first_report_level == second_report_level) then
                                lande_g = vacuum_speed_of_light_au*inverse_angular_momentum_norm*reduced_magnetic_elements( &
                                    & active_level_count* &
                & (first_report_level-1)+second_report_level)
                                lande_g_correction = 0.001160_real64*inverse_angular_momentum_norm* &
                & reduced_anomalous_elements(active_level_count*(first_report_level-1)+second_report_level)
                                write (hyperfine_output_unit, '(1x,1i3,5x,2a,5es20.10e3)') active_level_indices( &
                & first_report_level), &
                                    format_j_label(first_level_two_j_plus_one), &
                                    & parity_labels((level_parity_signs(first_report_level)+3)/2), &
                                    dipole_same_j_scale*reduced_hyperfine_elements(1,active_level_count*(first_report_level-1)+ &
                & second_report_level), quadrupole_same_j_scale*reduced_hyperfine_elements(3,active_level_count* &
                & (first_report_level-1)+second_report_level), &
                                    lande_g, lande_g_correction, lande_g + lande_g_correction
                            end if
                        end if
                    ! Off diagonal (J,J-1) A and B factors
                    case (2)
                        write (summary_output_unit, '(1x,1i3,5x,2a,2x,1i3,5x,2a,2es20.10e3)') &
                            active_level_indices(first_report_level), format_j_label(first_level_two_j_plus_one), &
                                parity_labels((level_parity_signs(first_report_level)+3)/2), active_level_indices(&
                            second_report_level), format_j_label(second_level_two_j_plus_one), &
                & parity_labels((level_parity_signs(second_report_level)+3)/2), dipole_delta_j_one_scale* &
                & reduced_hyperfine_elements(2, &
                                active_level_count*(first_report_level-1&
                            )+second_report_level), quadrupole_delta_j_one_scale*reduced_hyperfine_elements(4, &
                & active_level_count*(first_report_level-1)+second_report_level)
                    ! Off diagonal (J,J-2) B factor
                    case (4)
                        write (summary_output_unit, '(1x,1i3,5x,2a,2x,1i3,5x,2a,2es20.10e3)') &
                            active_level_indices(first_report_level), format_j_label(first_level_two_j_plus_one), &
                                parity_labels((level_parity_signs(first_report_level)+3)/2), active_level_indices(&
                            second_report_level), format_j_label(second_level_two_j_plus_one), &
                & parity_labels((level_parity_signs(second_report_level)+3)/2), 0.0_real64, &
                                quadrupole_delta_j_two_scale*reduced_hyperfine_elements(5,&
                            active_level_count*(first_report_level-1)+second_report_level)
                    end select
                end do
            end do
            two_nuclear_spin = nint(2.0_real64*nuclear_spin)
            ! Recouple the electronic tensors to total angular momentum F.
            !
            ! Loop over the states
            do first_recoupling_level = 1, active_level_count
                do second_recoupling_level = 1, active_level_count
                    first_level_two_j = level_two_j_plus_one(first_recoupling_level) - 1
                    second_level_two_j = level_two_j_plus_one(second_recoupling_level) - 1
                    if (.not.(second_level_two_j==first_level_two_j .and. second_level_two_j>0 .or. first_level_two_j> &
                & second_level_two_j)) cycle
                    ! Determine the possible F quantum numbers for the matrix element
                    lowest_two_f = max(abs(second_level_two_j - two_nuclear_spin),abs(first_level_two_j - two_nuclear_spin))
                    highest_two_f = min(second_level_two_j + two_nuclear_spin,first_level_two_j + two_nuclear_spin)
                    ! Loop over the possible F quantum numbers
                    wrote_matrix_heading = 0
                    do two_f = lowest_two_f, highest_two_f, 2
                        ! Phase factor
                        if (mod((two_nuclear_spin + second_level_two_j - two_f)/2,2) == 1) then
                            recoupling_phase = -1.0_real64
                        else
                            recoupling_phase = 1.0_real64
                        end if
                        recoupling_prefactor = recoupling_phase*sqrt((real(first_level_two_j, kind=real64) + 1.0_real64)* &
                & (real(two_nuclear_spin, kind=real64) + 1.0_real64))
                        !    Determine the Racah W coefficients.
                        call scott_fischer_racah_coefficient (two_nuclear_spin,second_level_two_j,two_nuclear_spin, &
                & first_level_two_j,two_f,2,dipole_racah_coefficient)
                        call scott_fischer_racah_coefficient (two_nuclear_spin,second_level_two_j,two_nuclear_spin, &
                & first_level_two_j,two_f,4,quadrupole_racah_coefficient)
                        ! Obtain and output matrix elements for J,J
                        if (second_level_two_j - first_level_two_j == 0) then
                            dipole_element_hartree = recoupling_prefactor*dipole_racah_coefficient* &
                & reduced_hyperfine_elements(1,active_level_count*(first_recoupling_level-1)+second_recoupling_level)* &
                & reduced_nuclear_dipole
                            quadrupole_element_hartree = recoupling_prefactor*quadrupole_racah_coefficient* &
                & reduced_hyperfine_elements(3,active_level_count*(first_recoupling_level-1)+second_recoupling_level)* &
                & reduced_nuclear_quadrupole
                            if (abs(dipole_element_hartree + quadrupole_element_hartree) > &
                                & contribution_magnitude_cutoff*10.0e-5_real64) then
                                if (wrote_matrix_heading == 0) write (summary_output_unit, '(/,/," Matrix elements:"/,/,&
                                    &" Level1  J Parity  Level2  J Parity    F ",4x,"Matrix element (a.u.)"/)')
                                wrote_matrix_heading = 1
                                write (summary_output_unit, '(1x,1i3,5x,2a,2x,1i3,5x,2a,1x,a,4x,1es20.10e3)') &
                                    active_level_indices(first_recoupling_level), format_j_label(first_level_two_j+1), &
                                        parity_labels((level_parity_signs(first_recoupling_level)+3)&
                                    /2), active_level_indices(second_recoupling_level), &
                & format_j_label(second_level_two_j+1), &
                                        parity_labels((level_parity_signs(second_recoupling_level)+3)/2), &
                                    format_j_label(two_f+1), dipole_element_hartree + quadrupole_element_hartree
                            end if
                        ! Obtain and output matrix elements for J,J-1
                        else if (abs(second_level_two_j - first_level_two_j) == 2) then
                            dipole_element_hartree = recoupling_prefactor*dipole_racah_coefficient* &
                & reduced_hyperfine_elements(2,active_level_count*(first_recoupling_level-1)+second_recoupling_level)* &
                & reduced_nuclear_dipole
                            quadrupole_element_hartree = recoupling_prefactor*quadrupole_racah_coefficient* &
                & reduced_hyperfine_elements(4,active_level_count*(first_recoupling_level-1)+second_recoupling_level)* &
                & reduced_nuclear_quadrupole
                            if (abs(dipole_element_hartree + quadrupole_element_hartree) > &
                                & contribution_magnitude_cutoff*10.0e-5_real64) then
                                if (wrote_matrix_heading == 0) write (summary_output_unit, '(/,/," Matrix elements:"/,/,&
                                    &" Level1  J Parity  Level2  J Parity    F ",4x,"Matrix element (a.u.)"/)')
                                wrote_matrix_heading = 1
                                write (summary_output_unit, '(1x,1i3,5x,2a,2x,1i3,5x,2a,1x,a,4x,1es20.10e3)') &
                                    active_level_indices(first_recoupling_level), format_j_label(first_level_two_j+1), &
                                        parity_labels((level_parity_signs(first_recoupling_level)+3)&
                                    /2), active_level_indices(second_recoupling_level), &
                & format_j_label(second_level_two_j+1), &
                                        parity_labels((level_parity_signs(second_recoupling_level)+3)/2), &
                                    format_j_label(two_f+1), dipole_element_hartree + quadrupole_element_hartree
                            end if
                        ! Obtain and output matrix elements for J,J-2
                        else if (abs(second_level_two_j - first_level_two_j) == 4) then
                            dipole_element_hartree = 0.0_real64
                            quadrupole_element_hartree = recoupling_prefactor*quadrupole_racah_coefficient* &
                & reduced_hyperfine_elements(5,active_level_count*(first_recoupling_level-1)+second_recoupling_level)* &
                & reduced_nuclear_quadrupole
                            if (abs(dipole_element_hartree + quadrupole_element_hartree) > &
                                & contribution_magnitude_cutoff*10.0e-5_real64) then
                                if (wrote_matrix_heading == 0) write (summary_output_unit, '(/,/," Matrix elements:"/,/,&
                                    &" Level1  J Parity  Level2  J Parity    F ",4x,"Matrix element (a.u.)"/)')
                                wrote_matrix_heading = 1
                                write (summary_output_unit, '(1x,1i3,5x,2a,2x,1i3,5x,2a,1x,a,4x,1es20.10e3)') &
                                    active_level_indices(first_recoupling_level), format_j_label(first_level_two_j+1), &
                                        parity_labels((level_parity_signs(first_recoupling_level)+3)&
                                    /2), active_level_indices(second_recoupling_level), &
                & format_j_label(second_level_two_j+1), &
                                        parity_labels((level_parity_signs(second_recoupling_level)+3)/2), &
                                    format_j_label(two_f+1), dipole_element_hartree + quadrupole_element_hartree
                            end if
                        else
                            dipole_element_hartree = 0.0_real64
                            quadrupole_element_hartree = 0.0_real64
                        end if
                    end do
                end do
            end do
        end if
        if (associated(reduced_hyperfine_elements)) then
            deallocate(reduced_hyperfine_elements)
        else
            write(error_unit,'(a)') "calculate_hyperfine_matrix_elements_mpi: reduced_hyperfine_elements is not allocated"
        end if
        if (associated(reduced_magnetic_elements)) then
            deallocate(reduced_magnetic_elements)
        else
            write(error_unit,'(a)') "calculate_hyperfine_matrix_elements_mpi: reduced_magnetic_elements is not allocated"
        end if
        if (associated(reduced_anomalous_elements)) then
            deallocate(reduced_anomalous_elements)
        else
            write(error_unit,'(a)') "calculate_hyperfine_matrix_elements_mpi: reduced_anomalous_elements is not allocated"
        end if
    end subroutine calculate_hyperfine_matrix_elements_mpi
end module calculate_hyperfine_matrix_elements_mpi_interface
