! Extract the occupations and coupling chains of a CSF pair into the angular workspace.
module csf_pair_quantum_numbers
    implicit none (type, external)

    ! Module interface
    private
    public :: prepare_csf_pair_quantum_numbers
contains
    subroutine prepare_csf_pair_quantum_numbers(bra_csf_index, ket_csf_index)
        ! Module dependencies
        use csf_pair_angular_state, only: bra_intermediate_couplings, ket_intermediate_couplings, bra_subshell_quantum_codes, &
            ket_subshell_quantum_codes, peel_orbital_indices, core_orbital_indices, core_orbital_count, peel_orbital_count, &
            bra_occupations, ket_occupations
        use orbital_csf_basis, only: orbital_count, orbital_two_j
        use csf_quantum_queries, only: csf_occupation, csf_subshell_quantum_code, csf_cumulative_coupling
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: bra_csf_index
        integer, intent(in) :: ket_csf_index

        ! Local declarations
        integer :: orbital, quantum_number_selector, peel_position, peel_orbital, capacity

        peel_orbital_count = 0
        core_orbital_count = 0
        do orbital = 1, orbital_count
            bra_occupations(orbital) = csf_occupation(orbital,bra_csf_index)
            ket_occupations(orbital) = csf_occupation(orbital,ket_csf_index)
            do quantum_number_selector = 1, 3
                bra_subshell_quantum_codes(quantum_number_selector,orbital) = &
                    csf_subshell_quantum_code(quantum_number_selector,orbital,bra_csf_index)
                ket_subshell_quantum_codes(quantum_number_selector,orbital) = &
                    csf_subshell_quantum_code(quantum_number_selector,orbital,ket_csf_index)
            end do

            ! Use the occupations already loaded for this pair. A shell full on
            ! only one side stays in the peel at its original orbital position.
            if (bra_occupations(orbital) == 0 .and. ket_occupations(orbital) == 0) cycle
            capacity = orbital_two_j(orbital) + 1
            if (bra_occupations(orbital) == capacity .and. ket_occupations(orbital) == capacity) then
                core_orbital_count = core_orbital_count + 1
                core_orbital_indices(core_orbital_count) = orbital
            else
                peel_orbital_count = peel_orbital_count + 1
                peel_orbital_indices(peel_orbital_count) = orbital
            end if
        end do
        do peel_position = 2, peel_orbital_count
            peel_orbital = peel_orbital_indices(peel_position)
            bra_intermediate_couplings(peel_position-1) = csf_cumulative_coupling(peel_orbital,bra_csf_index)
            ket_intermediate_couplings(peel_position-1) = csf_cumulative_coupling(peel_orbital,ket_csf_index)
        end do
    end subroutine prepare_csf_pair_quantum_numbers
end module csf_pair_quantum_numbers
