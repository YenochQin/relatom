! Contract the multipole operator with the initial and final states and report transition strengths.
module transition_strengths
    implicit none (type, external)

    ! Module interface
    private
    public :: calculate_oscillator_strengths
contains

    ! Traverse angular and mixing records in the same multipole and block-pair order.
    subroutine calculate_oscillator_strengths(report, name, paths, signed_elements, process_layout, &
        reduce_amplitudes, report_directory, reduce_angular_counts)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: error_unit, output_unit
        use calculation_state_files, only: state_files
        use run_report, only: terminal_report
        use biorthogonal_state_files, only: report_cache_output
        use transition_angular_generation, only: transition_cache_result
        use mixing_file_format, only: mixing_file
        use transition_basis_blocks, only: transition_csf_basis_ids
        use transition_basis_blocks, only: initial_transition_block_count, final_transition_block_count
        use atomic_calculation_state, only: electron_count
        use calculation_input_defaults, only: input_mixing_file_kind
        use eigenstate_expansions, only: final_shifted_eigenvalues, initial_shifted_eigenvalues, &
            final_csf_mixing_coefficients, initial_csf_mixing_coefficients
        use transition_matrix_workspace, only: transition_matrix_capacity, &
            cached_forward_babushkin_elements, cached_reverse_babushkin_elements, &
            cached_forward_coulomb_elements, cached_reverse_coulomb_elements, &
            cached_forward_magnetic_elements, cached_reverse_magnetic_elements, &
            cached_first_orbital_indices, cached_second_orbital_indices, &
            transition_coefficient_capacity, &
            transition_angular_coefficients, &
            transition_bra_csf_indices, transition_ket_csf_indices, transition_integral_coefficient_offsets, &
            packed_transition_integral_labels, requested_multipole_count, requested_multipole_codes
        use selected_level_indices, only: final_level_indices, initial_level_indices
        use level_symmetry_metadata, only: final_level_parity_signs, initial_level_parity_signs, final_level_two_j_plus_one, &
            initial_level_two_j_plus_one
        use transition_off_diagonal_flags, only: different_j_only

        ! Procedure interfaces
        use resize_transition_matrix_arrays_interface, only: resize_transition_matrix_arrays
        use resize_transition_integral_arrays_interface, only: resize_transition_integral_arrays
        use map_merged_orbitals_interface, only: map_merged_orbitals
        use transition_angular_generation, only: prepare_angular_coefficients, read_angular_block, sum_angular_sort_counts
        use read_transition_mixing_coefficients_interface, only: open_transition_mixing_pair, read_transition_mixing_coefficients

        use transition_level_pairs, only: process_transition_block, sum_amplitudes
        use transition_line_report, only: open_transition_csv, close_transition_csv
        implicit none (type, external)

        ! Arguments
        type(terminal_report), intent(inout) :: report
        character(*), intent(in) :: name(2)
        integer, intent(in), optional :: process_layout(2)
        procedure(sum_amplitudes), optional :: reduce_amplitudes
        procedure(sum_angular_sort_counts), optional :: reduce_angular_counts
        character(*), intent(in), optional :: report_directory

        logical, intent(in) :: signed_elements

        ! Local declarations
        type(mixing_file) :: initial_mixing, final_mixing
        type(transition_cache_result), allocatable :: caches(:)
        character(:), allocatable :: csv_path
        type(state_files), intent(in) :: paths(2)
        integer :: transition_type_index, transition_angular_unit, initial_csf_count, initial_orbital_count, &
            operator_parity, initial_block_index, final_csf_count, final_orbital_count, final_block_index
        logical :: unequal_j, same_initial_and_final_state, report_here
        same_initial_and_final_state = name(1) == name(2)
        report_here = .true.
        if (present(process_layout)) report_here = process_layout(2) == 0
        ! All ranks contract their local coefficients. Only rank zero writes the shared CSV.
        allocate(caches(requested_multipole_count))
        if (report_here) call open_transition_csv(name, input_mixing_file_kind == 0, signed_elements, csv_path, report_directory)
        call resize_transition_matrix_arrays (cached_first_orbital_indices, cached_second_orbital_indices, &
            cached_forward_babushkin_elements, cached_reverse_babushkin_elements, &
            cached_forward_coulomb_elements, cached_reverse_coulomb_elements, &
            cached_forward_magnetic_elements, cached_reverse_magnetic_elements, &
            packed_transition_integral_labels, transition_integral_coefficient_offsets, transition_matrix_capacity, 1)
        call resize_transition_integral_arrays (transition_bra_csf_indices, transition_ket_csf_indices, &
            transition_angular_coefficients, transition_coefficient_capacity, 1)
        call map_merged_orbitals
        do transition_type_index = 1, requested_multipole_count
            unequal_j = different_j_only(requested_multipole_codes(transition_type_index))
            call open_transition_mixing_pair(initial_mixing, final_mixing, paths, transition_csf_basis_ids, &
                same_initial_and_final_state)
            electron_count = initial_mixing%electron_count
            initial_csf_count = initial_mixing%csf_count
            initial_orbital_count = initial_mixing%orbital_count
            initial_transition_block_count = initial_mixing%block_count
            if (report_here .and. transition_type_index == 1) then
                write (output_unit, "(a,i0)") "  electron_count                 = ", electron_count
                write (output_unit, "(a,i0)") "  initial_csf_count              = ", initial_csf_count
                write (output_unit, "(a,i0)") "  initial_orbital_count          = ", initial_orbital_count
                write (output_unit, "(a,i0)") "  initial_transition_block_count = ", initial_transition_block_count
                write (output_unit, *)
            end if

            ! Reuse or generate angular coefficients for all pairs of blocks.
            call prepare_angular_coefficients(operator_parity, transition_type_index, name, transition_angular_unit, &
                caches(transition_type_index), process_layout, reduce_angular_counts)
            do initial_block_index = 1, initial_transition_block_count
                call read_transition_mixing_coefficients(initial_mixing, 1)

                ! Scan every final block for each initial block.
                final_mixing%current_block_index = 0
                electron_count = final_mixing%electron_count
                final_csf_count = final_mixing%csf_count
                final_orbital_count = final_mixing%orbital_count
                final_transition_block_count = final_mixing%block_count
                if (report_here .and. transition_type_index == 1 .and. initial_block_index == 1) then
                    write (output_unit, "(a,i0)") "  electron_count                 = ", electron_count
                    write (output_unit, "(a,i0)") "  final_csf_count                = ", final_csf_count
                    write (output_unit, "(a,i0)") "  final_orbital_count            = ", final_orbital_count
                    write (output_unit, "(a,i0)") "  final_transition_block_count   = ", final_transition_block_count
                    write (output_unit, *)
                end if

                do final_block_index = 1, final_transition_block_count
                    call read_transition_mixing_coefficients(final_mixing, 2)
                    call read_angular_block(transition_angular_unit,initial_block_index,final_block_index,process_layout)
                    call process_transition_block(operator_parity, unequal_j, same_initial_and_final_state, report_here, &
                        signed_elements, reduce_amplitudes)
                    ! Release this final block before advancing its cursor.
                    if (associated(final_shifted_eigenvalues)) then
                        deallocate(final_shifted_eigenvalues)
                    else
                        write(error_unit,'(a)') "calculate_oscillator_strengths: final_shifted_eigenvalues is not allocated"
                    end if
                    if (associated(final_csf_mixing_coefficients)) then
                        deallocate(final_csf_mixing_coefficients)
                    else
                        write(error_unit,'(a)') "calculate_oscillator_strengths: final_csf_mixing_coefficients is not allocated"
                    end if
                    if (associated(final_level_indices)) then
                        deallocate(final_level_indices)
                    else
                        write(error_unit,'(a)') "calculate_oscillator_strengths: final_level_indices is not allocated"
                    end if
                    if (associated(final_level_two_j_plus_one)) then
                        deallocate(final_level_two_j_plus_one)
                    else
                        write(error_unit,'(a)') "calculate_oscillator_strengths: final_level_two_j_plus_one is not allocated"
                    end if
                    if (associated(final_level_parity_signs)) then
                        deallocate(final_level_parity_signs)
                    else
                        write(error_unit,'(a)') "calculate_oscillator_strengths: final_level_parity_signs is not allocated"
                    end if

                end do
                ! Keep the initial block until all final blocks have been processed.
                if (associated(initial_shifted_eigenvalues)) then
                    deallocate(initial_shifted_eigenvalues)
                else
                    write(error_unit,'(a)') "calculate_oscillator_strengths: initial_shifted_eigenvalues is not allocated"
                end if
                if (associated(initial_csf_mixing_coefficients)) then
                    deallocate(initial_csf_mixing_coefficients)
                else
                    write(error_unit,'(a)') "calculate_oscillator_strengths: initial_csf_mixing_coefficients is not allocated"
                end if
                if (associated(initial_level_indices)) then
                    deallocate(initial_level_indices)
                else
                    write(error_unit,'(a)') "calculate_oscillator_strengths: initial_level_indices is not allocated"
                end if
                if (associated(initial_level_two_j_plus_one)) then
                    deallocate(initial_level_two_j_plus_one)
                else
                    write(error_unit,'(a)') "calculate_oscillator_strengths: initial_level_two_j_plus_one is not allocated"
                end if
                if (associated(initial_level_parity_signs)) then
                    deallocate(initial_level_parity_signs)
                else
                    write(error_unit,'(a)') "calculate_oscillator_strengths: initial_level_parity_signs is not allocated"
                end if

            end do
            ! Both same-state cursors share one connected unit.
            if (.not. same_initial_and_final_state) close(final_mixing%unit)
            close(initial_mixing%unit)
            close(transition_angular_unit)
        end do
        if (allocated(requested_multipole_codes)) then
            deallocate(requested_multipole_codes)
        else
            write(error_unit,'(a)') "calculate_oscillator_strengths: requested_multipole_codes is not allocated"
        end if
        call resize_transition_matrix_arrays (cached_first_orbital_indices, cached_second_orbital_indices, &
            cached_forward_babushkin_elements, cached_reverse_babushkin_elements, &
            cached_forward_coulomb_elements, cached_reverse_coulomb_elements, &
            cached_forward_magnetic_elements, cached_reverse_magnetic_elements, &
            packed_transition_integral_labels, transition_integral_coefficient_offsets, transition_matrix_capacity, 3)
        call resize_transition_integral_arrays (transition_bra_csf_indices, transition_ket_csf_indices, &
            transition_angular_coefficients, transition_coefficient_capacity, 3)
        if (report_here) then
            call close_transition_csv()
            call report%output(merge("Phase CSV     ", "Transition CSV", signed_elements), csv_path)
            do transition_type_index = 1, size(caches)
                associate (cache => caches(transition_type_index))
                    if (present(process_layout)) then
                        call report_cache_output(report, "Angular cache", cache%path, cache%written, process_layout(1))
                    else
                        call report_cache_output(report, "Angular cache", cache%path, cache%written)
                    end if
                end associate
            end do
        end if
    end subroutine calculate_oscillator_strengths
end module transition_strengths
