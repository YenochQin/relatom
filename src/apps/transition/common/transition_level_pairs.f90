module transition_level_pairs
    use, intrinsic :: iso_fortran_env, only: real64
    implicit none (type, external)
    private
    public :: process_transition_block, sum_amplitudes

    abstract interface
        subroutine sum_amplitudes(primary, babushkin)
            import real64
            implicit none (type, external)
            real(real64), intent(inout) :: primary, babushkin
        end subroutine sum_amplitudes
    end interface
contains
    subroutine process_transition_block(operator_parity, unequal_j, same_state, report_here, signed_elements, reduce_amplitudes)
        use angular_momentum_triangle, only: satisfies_angular_triangle
        use atomic_calculation_state, only: speed_of_light_au, hartree_to_wavenumber_cm
        use build_transition_bessel_functions_interface, only: build_transition_bessel_functions
        use eigenstate_expansions, only: final_hamiltonian_energy_shift, initial_hamiltonian_energy_shift, &
            final_shifted_eigenvalues, initial_shifted_eigenvalues
        use level_symmetry_metadata, only: initial_level_two_j_plus_one, final_level_two_j_plus_one, &
            initial_level_parity_signs, final_level_parity_signs
        use selected_level_indices, only: initial_level_count, final_level_count
        use transition_matrix_workspace, only: transition_multipole_rank, transition_multipole_type
        use transition_csf_contraction, only: contract_transition_amplitudes
        use radiative_line_strengths, only: calculate_radiative_line, radiative_line
        use transition_line_report, only: write_transition_line
        integer, intent(in) :: operator_parity
        logical, intent(in) :: unequal_j, same_state, report_here, signed_elements
        procedure(sum_amplitudes), optional :: reduce_amplitudes
        integer :: initial_level_index, final_level_index, multipole_rank
        real(real64) :: frequency, energy_gap, primary_amplitude, babushkin_amplitude
        type(radiative_line) :: line

        multipole_rank = transition_multipole_rank
        if (multipole_rank <= 0) return
        transition_multipole_type = merge(0, 1, (-1)**multipole_rank == operator_parity)
        do initial_level_index = 1, initial_level_count
            do final_level_index = 1, final_level_count
                if (unequal_j .and. initial_level_two_j_plus_one(initial_level_index) == final_level_two_j_plus_one &
                    (final_level_index)) cycle
                if (satisfies_angular_triangle(initial_level_two_j_plus_one(initial_level_index), &
                    final_level_two_j_plus_one(final_level_index), 2*multipole_rank+1) == 0) cycle
                if (initial_level_parity_signs(initial_level_index)*final_level_parity_signs(final_level_index)* &
                    operator_parity < 0) cycle
                energy_gap = final_shifted_eigenvalues(final_level_index) + final_hamiltonian_energy_shift - &
                    initial_shifted_eigenvalues(initial_level_index) - initial_hamiltonian_energy_shift
                ! Visit one orientation of each same-state pair and keep the signed frequency until reporting.
                if (abs(energy_gap) <= 0.0_real64 .or. (same_state .and. energy_gap < 0.0_real64)) cycle
                frequency = -energy_gap
                call build_transition_bessel_functions(frequency/speed_of_light_au)
                call contract_transition_amplitudes(primary_amplitude, babushkin_amplitude, initial_level_index, final_level_index)
                ! Combine the signed contributions before forming rates or line strengths.
                if (present(reduce_amplitudes)) call reduce_amplitudes(primary_amplitude, babushkin_amplitude)
                if (.not. report_here) cycle

                line = calculate_radiative_line(initial_level_index, final_level_index, frequency, hartree_to_wavenumber_cm, &
                    primary_amplitude, babushkin_amplitude)
                call write_transition_line(line, initial_level_index, final_level_index, same_state, signed_elements)
            end do
        end do
    end subroutine process_transition_block
end module transition_level_pairs
