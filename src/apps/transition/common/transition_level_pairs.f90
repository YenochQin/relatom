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
    subroutine process_transition_block(same_state, report_here, signed_elements, reduce_amplitudes)
        use transition_radial_factors, only: multipole_factors, prepare_multipole_factors
        use atomic_unit_conversions, only: hartree_to_wavenumber_cm
        use build_transition_bessel_functions_interface, only: build_transition_bessel_functions
        use eigenstate_expansions, only: final_hamiltonian_energy_shift, initial_hamiltonian_energy_shift, &
            final_shifted_eigenvalues, initial_shifted_eigenvalues
        use selected_level_indices, only: initial_level_count, final_level_count
        use transition_matrix_workspace, only: transition_multipole_rank
        use transition_csf_contraction, only: contract_transition_amplitudes
        use radiative_line_strengths, only: calculate_radiative_line, radiative_line
        use transition_line_report, only: write_transition_line
        logical, intent(in) :: same_state, report_here, signed_elements
        procedure(sum_amplitudes), optional :: reduce_amplitudes
        integer :: initial_level_index, final_level_index, multipole_rank
        real(real64) :: frequency, energy_gap, primary_amplitude, babushkin_amplitude
        type(radiative_line) :: line
        type(multipole_factors) :: factors
        logical :: prepared

        multipole_rank = transition_multipole_rank
        if (multipole_rank <= 0) return
        prepared = .false.
        ! The directory has already checked J, parity and the unequal-J option.
        do initial_level_index = 1, initial_level_count
            do final_level_index = 1, final_level_count
                energy_gap = final_shifted_eigenvalues(final_level_index) + final_hamiltonian_energy_shift - &
                    initial_shifted_eigenvalues(initial_level_index) - initial_hamiltonian_energy_shift
                ! Visit one orientation of each same-state pair and keep the signed frequency until reporting.
                if (abs(energy_gap) <= 0.0_real64 .or. (same_state .and. energy_gap < 0.0_real64)) cycle
                ! Defer setup for blocks with no eligible level pairs.
                if (.not.prepared) then
                    call prepare_multipole_factors(factors)
                    prepared = .true.
                end if
                frequency = -energy_gap
                call build_transition_bessel_functions(frequency/factors%light_speed,factors)
                call contract_transition_amplitudes(primary_amplitude,babushkin_amplitude,initial_level_index, &
                    final_level_index,factors)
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
