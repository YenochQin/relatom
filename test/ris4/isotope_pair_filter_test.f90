program isotope_pair_filter_test
    use one_electron_csf_filter, only: check_one_electron_csf_pair
    use two_electron_csf_filter, only: check_two_electron_csf_pair
    use isotope_pair_filter, only: occupation_change, screen_isotope_pair, one_body, two_body
    use orbital_csf_basis, only: orbital_count, orbital_kappa, csf_subshell_occupations
    implicit none (type, external)

    type(occupation_change) :: change
    integer :: column, row, order, distance, changed, orbital, delta(6)
    logical :: expected, accepted

    orbital_count = 6
    orbital_kappa(:6) = [-1, -1, 1, -2, -3, -3]
    allocate(csf_subshell_occupations(6,10))
    ! Equal occupations with distinct couplings, single transfers of both
    ! kappa classes, and double transfers involving two to four subshells.
    csf_subshell_occupations(:,1) = [1, 1, 1, 1, 0, 0]
    csf_subshell_occupations(:,2) = csf_subshell_occupations(:,1)
    csf_subshell_occupations(:,3) = [2, 0, 1, 1, 0, 0]
    csf_subshell_occupations(:,4) = [1, 1, 0, 2, 0, 0]
    csf_subshell_occupations(:,5) = [0, 2, 1, 1, 0, 0]
    csf_subshell_occupations(:,6) = [0, 0, 1, 1, 2, 0]
    csf_subshell_occupations(:,7) = [0, 0, 1, 1, 1, 1]
    csf_subshell_occupations(:,8) = [0, 0, 0, 0, 3, 1]
    csf_subshell_occupations(:,9) = [0, 0, 0, 0, 0, 4]
    csf_subshell_occupations(:,10) = [0, 0, 0, 0, 2, 2]

    do column = 1, size(csf_subshell_occupations,2)
        do row = 1, size(csf_subshell_occupations,2)
            delta = int(csf_subshell_occupations(:,column)) - int(csf_subshell_occupations(:,row))
            distance = sum(abs(delta))
            do order = one_body, two_body
                if (order == one_body) then
                    expected = column == row .or. (distance == 2 .and. dot_product(delta,orbital_kappa(:6)) == 0)
                else
                    expected = distance <= 4 .and. maxval(abs(delta)) <= 2
                end if
                accepted = screen_isotope_pair(column, row, order, change)
                if (accepted .neqv. expected) error stop "incorrect occupation decision"
                if (.not. accepted) cycle
                if (order == one_body) then
                    if (check_one_electron_csf_pair(column,row) /= 1) error stop "one-body shared filter rejected pair"
                else
                    if (check_two_electron_csf_pair(column,row) /= 1) error stop "two-body shared filter rejected pair"
                end if
                if (change%distance /= distance .or. change%transfers /= distance/2) error stop "transfer order"
                changed = count(delta /= 0)
                if (change%count /= changed) error stop "changed orbital count"
                if (any(change%orbital(:changed) /= pack([(orbital,orbital=1,6)],delta /= 0))) error stop "orbital order"
                if (any(change%delta(:changed) /= pack(delta,delta /= 0))) error stop "signed differences"
            end do
        end do
    end do

    call check_pair_workspace()
contains
    subroutine check_pair_workspace()
        use csf_pair_quantum_numbers, only: prepare_csf_pair_quantum_numbers
        use csf_coupling_data, only: csf_angular_codes, csf_subshell_quantum_codes
        use csf_pair_angular_state, only: core_orbital_count, core_orbital_indices, peel_orbital_count, &
            peel_orbital_indices, bra_subshell_quantum_codes, ket_subshell_quantum_codes, &
            bra_intermediate_couplings, ket_intermediate_couplings
        use orbital_csf_basis, only: orbital_two_j
        integer :: side, index

        ! Distinct markers expose accidental reuse across CSFs, even with equal occupations.
        orbital_two_j(:6) = 2*abs(orbital_kappa(:6)) - 1
        allocate(csf_subshell_quantum_codes(6,3,2), csf_angular_codes(6,2))
        do side = 1, 2
            do index = 1, 6
                csf_subshell_quantum_codes(index,:,side) = [index, index+10, index+20] + 30*side
                csf_angular_codes(index,side) = index + 10*side
            end do
        end do
        csf_subshell_occupations(:,1) = [2, 0, 2, 2, 0, 1]
        csf_subshell_occupations(:,2) = [2, 0, 1, 2, 0, 2]
        call prepare_csf_pair_quantum_numbers(1,2)
        if (core_orbital_count /= 1 .or. core_orbital_indices(1) /= 1) error stop "common core"
        if (peel_orbital_count /= 3 .or. any(peel_orbital_indices(:3) /= [3,4,6])) error stop "ordered peel"
        if (any(bra_intermediate_couplings(:2) /= [14,16])) error stop "bra coupling"
        if (any(ket_intermediate_couplings(:2) /= [24,26])) error stop "ket coupling"

        csf_subshell_occupations(:,2) = csf_subshell_occupations(:,1)
        call prepare_csf_pair_quantum_numbers(2,1)
        if (core_orbital_count /= 2 .or. any(core_orbital_indices(:2) /= [1,3])) error stop "updated core"
        if (peel_orbital_count /= 2 .or. any(peel_orbital_indices(:2) /= [4,6])) error stop "updated peel"
        if (bra_intermediate_couplings(1) /= 26 .or. ket_intermediate_couplings(1) /= 16) error stop "coupling refresh"
        if (any(bra_subshell_quantum_codes(:,:6) /= transpose(csf_subshell_quantum_codes(:,:,2)))) error stop "bra codes"
        if (any(ket_subshell_quantum_codes(:,:6) /= transpose(csf_subshell_quantum_codes(:,:,1)))) error stop "ket codes"
    end subroutine check_pair_workspace
end program isotope_pair_filter_test
