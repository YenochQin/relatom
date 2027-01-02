! Evaluate one or more one-electron tensors for the same ordered pair of CSFs.
module one_electron_tensor_coefficients
    use iso_fortran_env, only: real64
    use grasp_parameters, only: max_orbitals
    use numeric_constants, only: zero
    use orbital_csf_basis, only: orbital_count, orbital_kappa, orbital_two_j
    use csf_pair_angular_state, only: bra_intermediate_couplings, ket_intermediate_couplings, &
        bra_subshell_quantum_codes, ket_subshell_quantum_codes, peel_orbital_indices, peel_orbital_count, bra_occupations
    use angular_momentum_triangle, only: satisfies_angular_triangle
    use csf_quantum_queries, only: csf_parity_code, csf_total_j_code
    use csf_pair_quantum_numbers, only: prepare_one_electron_pair
    use one_electron_tensor_same_subshell, only: calculate_tensor_same_subshell_coefficient
    use one_electron_tensor_between_subshells, only: calculate_tensor_transfer_coefficient
    implicit none (type, external)
    private
    public :: calculate_one_electron_tensor_coefficients, calculate_one_electron_tensors

    public :: calculate_selected_tensors

    type :: tensor_pair
        integer :: bra_j = 0, ket_j = 0, parity = 0
        integer :: bra_position = 0, ket_position = 0
        logical :: prepared = .false., allowed = .true.
    end type
contains
    ! Keep the original single-rank interface, including the zero-parity wildcard.
    subroutine calculate_one_electron_tensor_coefficients(tensor_rank,operator_parity,bra_csf_index,ket_csf_index, &
        bra_orbital_index,ket_orbital_index,shell_coefficients)
        integer, intent(in) :: tensor_rank, operator_parity, bra_csf_index, ket_csf_index
        integer, intent(out) :: bra_orbital_index, ket_orbital_index
        real(real64), intent(out) :: shell_coefficients(max_orbitals)
        type(tensor_pair) :: pair

        call evaluate_rank(pair,bra_csf_index,ket_csf_index,tensor_rank,operator_parity, &
            bra_orbital_index,ket_orbital_index,shell_coefficients)
    end subroutine calculate_one_electron_tensor_coefficients

    ! The prepared chain belongs to the current pair. Do not interleave other
    ! users of the angular workspace until all requested ranks are complete.
    subroutine calculate_one_electron_tensors(ranks,parities,bra,ket,bra_orbitals,ket_orbitals,coefficients)
        integer, intent(in) :: ranks(:), parities(size(ranks)), bra, ket
        integer, intent(out) :: bra_orbitals(size(ranks)), ket_orbitals(size(ranks))
        real(real64), intent(out) :: coefficients(max_orbitals,size(ranks))
        integer :: k
        type(tensor_pair) :: pair

        do k = 1,size(ranks)
            call evaluate_rank(pair,bra,ket,ranks(k),parities(k),bra_orbitals(k),ket_orbitals(k),coefficients(:,k))
        end do
    end subroutine calculate_one_electron_tensors

    ! For symmetry-verified blocks only: the caller has applied total J,
    ! parity and operator options to every rank. A rejected occupation pair
    ! returns coupled=false; no orbital or coefficient column is then valid.
    subroutine calculate_selected_tensors(ranks,bra,ket,coupled,left,right,values)
        integer, intent(in) :: ranks(:),bra,ket
        logical, intent(out) :: coupled
        integer, intent(out) :: left(size(ranks)),right(size(ranks))
        real(real64), intent(out) :: values(max_orbitals,size(ranks))
        integer :: bra_position,ket_position,k

        call prepare_one_electron_pair(bra,ket,bra_position,ket_position,coupled)
        if (.not.coupled) return
        do k = 1,size(ranks)
            left(k) = 0
            right(k) = 0
            values(:,k) = zero
            call evaluate_prepared(ranks(k),bra,ket,bra_position,ket_position,left(k),right(k),values(:,k))
        end do
    end subroutine calculate_selected_tensors

    subroutine evaluate_rank(pair,bra,ket,rank,parity,left,right,values)
        type(tensor_pair), intent(inout) :: pair
        integer, intent(in) :: bra, ket, rank, parity
        integer, intent(out) :: left, right
        real(real64), intent(out) :: values(max_orbitals)

        left = 0
        right = 0
        values = zero
        if (.not.pair%allowed) return
        if (pair%bra_j == 0) then
            pair%bra_j = csf_total_j_code(bra)
            pair%ket_j = csf_total_j_code(ket)
        end if
        if (satisfies_angular_triangle(pair%bra_j,pair%ket_j,2*rank+1) == 0) return
        if (parity /= 0) then
            if (pair%parity == 0) pair%parity = csf_parity_code(bra)*csf_parity_code(ket)
            if (pair%parity*parity /= 1) return
        end if
        if (.not.pair%prepared) then
            call prepare_one_electron_pair(bra,ket,pair%bra_position,pair%ket_position,pair%allowed)
            if (.not.pair%allowed) return
            pair%prepared = .true.
        end if
        call evaluate_prepared(rank,bra,ket,pair%bra_position,pair%ket_position,left,right,values)
    end subroutine evaluate_rank

    subroutine evaluate_prepared(rank,bra,ket,bra_position,ket_position,left,right,values)
        integer, intent(in) :: rank, bra, ket, bra_position, ket_position
        integer, intent(inout) :: left, right
        real(real64), intent(inout) :: values(max_orbitals)
        integer :: position, orbital, j_code
        logical :: closed

        if (bra_position /= 0) then
            ! A transfer returns the two full orbital indices and one coefficient.
            left = peel_orbital_indices(bra_position)
            right = peel_orbital_indices(ket_position)
            if (satisfies_angular_triangle(2*abs(orbital_kappa(left)),2*abs(orbital_kappa(right)),2*rank+1) == 0) return
            call calculate_tensor_transfer_coefficient(peel_orbital_count,rank,bra_position,ket_position,values(1))
            return
        end if

        ! For equal occupations, position is also the insertion point of a
        ! closed shell. Only a partly occupied shell advances the peel cursor.
        position = 1
        do orbital = 1,orbital_count
            if (bra_occupations(orbital) == 0) cycle
            left = orbital
            right = orbital
            closed = bra_occupations(orbital) == orbital_two_j(orbital)+1
            j_code = 2*abs(orbital_kappa(orbital))
            if (satisfies_angular_triangle(j_code,j_code,2*rank+1) /= 0) then
                if (closed) then
                    call evaluate_closed_shell(rank,bra,ket,position,orbital,values(orbital))
                else
                    call calculate_tensor_same_subshell_coefficient(peel_orbital_count,rank,bra,ket, &
                        position,position,values(orbital))
                end if
            end if
            if (.not.closed) position = position+1
        end do
    end subroutine evaluate_prepared

    ! A closed shell carries J=0. Insert one orbital and duplicate the preceding
    ! cumulative J, or use the original first shell's J at either leading slot.
    ! Restore every live entry even when recoupling returns a zero coefficient.
    subroutine evaluate_closed_shell(rank,bra,ket,position,orbital,value)
        integer, intent(in) :: rank, bra, ket, position, orbital
        real(real64), intent(out) :: value
        integer :: n, j, first, node

        n = peel_orbital_count
        node = max(1,position-1)
        if (n > 0) then
            do j = n-1,node,-1
                bra_intermediate_couplings(j+1) = bra_intermediate_couplings(j)
                ket_intermediate_couplings(j+1) = ket_intermediate_couplings(j)
            end do
            if (position <= 2) then
                first = peel_orbital_indices(1)
                bra_intermediate_couplings(1) = bra_subshell_quantum_codes(3,first)
                ket_intermediate_couplings(1) = ket_subshell_quantum_codes(3,first)
            else
                bra_intermediate_couplings(node) = bra_intermediate_couplings(node-1)
                ket_intermediate_couplings(node) = ket_intermediate_couplings(node-1)
            end if
        end if
        do j = n,position,-1
            peel_orbital_indices(j+1) = peel_orbital_indices(j)
        end do
        peel_orbital_indices(position) = orbital
        call calculate_tensor_same_subshell_coefficient(n+1,rank,bra,ket,position,position,value)
        do j = position,n
            peel_orbital_indices(j) = peel_orbital_indices(j+1)
        end do
        do j = node,n-1
            bra_intermediate_couplings(j) = bra_intermediate_couplings(j+1)
            ket_intermediate_couplings(j) = ket_intermediate_couplings(j+1)
        end do
    end subroutine evaluate_closed_shell
end module one_electron_tensor_coefficients
