! Extract the occupations and coupling chains of a CSF pair into the angular workspace.
module csf_pair_quantum_numbers
    use csf_pair_angular_state, only: bra_intermediate_couplings, ket_intermediate_couplings, bra_subshell_quantum_codes, &
        ket_subshell_quantum_codes, peel_orbital_indices, core_orbital_indices, core_orbital_count, peel_orbital_count, &
        bra_occupations, ket_occupations
    use orbital_csf_basis, only: orbital_count, orbital_two_j
    use csf_quantum_queries, only: csf_occupation_pair, csf_subshell_code_pair, csf_cumulative_coupling
    implicit none (type, external)
    private
    public :: prepare_csf_pair_quantum_numbers, prepare_one_electron_pair
contains
    ! General entry point, including pairs connected only by a two-electron operator.
    subroutine prepare_csf_pair_quantum_numbers(bra_csf_index, ket_csf_index)
        integer, intent(in) :: bra_csf_index, ket_csf_index
        integer :: orbital, bra_position, ket_position

        do orbital = 1,orbital_count
            call csf_occupation_pair(orbital,bra_csf_index,ket_csf_index,bra_occupations(orbital),ket_occupations(orbital))
        end do
        call prepare_couplings(bra_csf_index,ket_csf_index,0,0,bra_position,ket_position)
    end subroutine prepare_csf_pair_quantum_numbers

    subroutine prepare_one_electron_pair(bra_index, ket_index, bra_position, ket_position, allowed)
        use one_electron_csf_filter, only: scan_one_electron_occupations
        integer, intent(in) :: bra_index, ket_index
        integer, intent(out) :: bra_position, ket_position
        logical, intent(out) :: allowed
        integer :: added, removed

        allowed = scan_one_electron_occupations(bra_index,ket_index,bra_occupations,ket_occupations,added,removed)
        if (.not.allowed) then
            bra_position = 0
            ket_position = 0
            peel_orbital_count = 0
            core_orbital_count = 0
            return
        end if
        call prepare_couplings(bra_index,ket_index,added,removed,bra_position,ket_position)
    end subroutine prepare_one_electron_pair

    ! Both callers have populated the two occupation arrays in full.
    subroutine prepare_couplings(bra_index, ket_index, added, removed, bra_position, ket_position)
        integer, intent(in) :: bra_index, ket_index, added, removed
        integer, intent(out) :: bra_position, ket_position
        integer :: orbital, capacity, position

        bra_position = 0
        ket_position = 0
        peel_orbital_count = 0
        core_orbital_count = 0
        do orbital = 1,orbital_count
            call csf_subshell_code_pair(orbital,bra_index,ket_index,bra_subshell_quantum_codes(:,orbital), &
                ket_subshell_quantum_codes(:,orbital))

            ! A shell full on only one side stays in the active chain.
            if (bra_occupations(orbital) == 0 .and. ket_occupations(orbital) == 0) cycle
            capacity = orbital_two_j(orbital)+1
            if (bra_occupations(orbital) == capacity .and. ket_occupations(orbital) == capacity) then
                core_orbital_count = core_orbital_count+1
                core_orbital_indices(core_orbital_count) = orbital
            else
                peel_orbital_count = peel_orbital_count+1
                if (orbital == added) bra_position = peel_orbital_count
                if (orbital == removed) ket_position = peel_orbital_count
                peel_orbital_indices(peel_orbital_count) = orbital
            end if
        end do
        do position = 2,peel_orbital_count
            orbital = peel_orbital_indices(position)
            bra_intermediate_couplings(position-1) = csf_cumulative_coupling(orbital,bra_index)
            ket_intermediate_couplings(position-1) = csf_cumulative_coupling(orbital,ket_index)
        end do
    end subroutine prepare_couplings
end module csf_pair_quantum_numbers
