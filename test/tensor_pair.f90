! Exercise one prepared CSF pair in several rank orders, including rejections.
program tensor_pair_test
    use iso_fortran_env, only: int8, int64, real64
    use grasp_parameters, only: max_orbitals, csf_total_j_slot, csf_parity_slot, csf_angular_code_count
    use orbital_csf_basis, only: orbital_count, csf_count, orbital_kappa, orbital_principal_n, orbital_two_j, &
        orbital_l, csf_subshell_occupations
    use csf_coupling_data, only: csf_angular_codes, csf_subshell_quantum_codes
    use csf_pair_angular_state, only: peel_orbital_count, core_orbital_count, peel_orbital_indices, core_orbital_indices, &
        bra_intermediate_couplings, ket_intermediate_couplings, bra_occupations, ket_occupations, &
        bra_subshell_quantum_codes, ket_subshell_quantum_codes
    use csf_pair_quantum_numbers, only: prepare_csf_pair_quantum_numbers, prepare_one_electron_pair
    use one_electron_csf_filter, only: check_one_electron_csf_pair
    use one_electron_tensor_coefficients, only: calculate_one_electron_tensor_coefficients, calculate_one_electron_tensors
    use one_electron_tensor_coefficients, only: calculate_selected_tensors
    use log_factorial_table, only: initialize_log_factorial_table
    implicit none (type, external)
    integer :: a, b
    logical :: allowed

    call initialize_log_factorial_table
    orbital_count = 7
    csf_count = 6
    orbital_kappa(:7) = -1
    orbital_two_j(:7) = 1
    orbital_l(:7) = 0
    orbital_principal_n(:7) = [1,2,3,4,5,6,7]
    allocate(csf_subshell_occupations(7,6),csf_subshell_quantum_codes(7,3,6),csf_angular_codes(csf_angular_code_count,6))
    csf_subshell_quantum_codes = 0
    csf_angular_codes = 0
    csf_angular_codes(csf_parity_slot,:) = 1
    ! Three active s shells. Closed shells precede, separate and follow them.
    call state(1,[2,1,2,1,2,1,2],[1,2,2,1,1,2,2])
    call state(2,[2,1,2,1,2,1,2],[1,2,2,3,3,2,2])
    call state(3,[1,2,2,1,2,1,2],[2,2,2,1,1,2,2])
    call state(4,[2,1,2,1,2,1,2],[1,2,2,3,3,4,4])
    call state(5,[2,0,0,0,0,0,0],[1,1,1,1,1,1,1])
    call state(6,[0,0,2,1,2,0,0],[1,1,1,2,2,2,2])

    call prepare_one_electron_pair(1,3,a,b,allowed)
    if (.not.allowed .or. a /= 1 .or. b /= 2) error stop "transfer direction"
    if (peel_orbital_count /= 4 .or. any(peel_orbital_indices(:4) /= [1,2,4,6])) error stop "one-sided closed shells"
    call prepare_one_electron_pair(3,1,a,b,allowed)
    if (.not.allowed .or. a /= 2 .or. b /= 1) error stop "reverse transfer"
    call compare(1,1)
    call compare(1,2)
    call compare(2,1)
    call compare(1,3)
    call compare(3,1)
    call compare(4,4)
    call selected(4,4,[3,1,2],1)
    call selected(1,2,[1],1)
    call selected(1,3,[1],1)
    call compare(5,5)
    call compare(6,6)

    ! Invalid single transfers, including two changes of the same sign.
    call reject([1,1,2,1,2,1,2])
    call reject([1,1,1,1,2,1,2])
    call reject([2,2,2,2,2,1,2])
    call reject([1,2,1,2,2,1,2])
    call reject([0,1,2,1,2,1,2])
    ! The general path must still accept a two-electron transfer.
    csf_subshell_occupations(:,3) = [integer(int8) :: 0,1,2,2,2,2,2]
    call prepare_csf_pair_quantum_numbers(1,3)
    if (peel_orbital_count /= 4 .or. any(peel_orbital_indices(:4) /= [1,2,4,6])) error stop "general pair filtered"
    ! A zero parity must also allow a transfer between opposite parities.
    orbital_kappa(2) = 1
    orbital_l(2) = 1
    call state(1,[1,0,0,0,0,0,0],[2,2,2,2,2,2,2])
    call state(2,[0,1,0,0,0,0,0],[1,2,2,2,2,2,2])
    csf_angular_codes(csf_parity_slot,2) = -1
    call opposite_parity()
    call selected(1,2,[1],-1)
contains
    subroutine selected(bra,ket,orders,parity)
        integer, intent(in) :: bra,ket,orders(:),parity
        integer :: left(size(orders)),right(size(orders)),i,l,r
        real(real64) :: values(max_orbitals,size(orders)),single(max_orbitals)
        logical :: coupled

        call calculate_selected_tensors(orders,bra,ket,coupled,left,right,values)
        if (.not.coupled) error stop "Valid occupation pair rejected"
        do i = 1,size(orders)
            call calculate_one_electron_tensor_coefficients(orders(i),parity,bra,ket,l,r,single)
            if (left(i) /= l .or. right(i) /= r) error stop "Selected tensor orbitals"
            if (any(transfer(values(:,i),[0_int64]) /= transfer(single,[0_int64]))) error stop "Selected tensor weights"
        end do
    end subroutine selected

    subroutine opposite_parity()
        real(real64) :: values(max_orbitals,3)
        integer :: left(3), right(3)

        call calculate_one_electron_tensors([1,1,1],[1,0,-1],1,2,left,right,values)
        if (any(left /= [0,1,1]) .or. any(right /= [0,2,2])) error stop "opposite parity transfer"
        if (any(transfer(values(:,1),[0_int64]) /= 0)) error stop "forbidden transfer"
        if (abs(values(1,2)) < 1.0e-10_real64 .or. &
            any(transfer(values(:,2),[0_int64]) /= transfer(values(:,3),[0_int64]))) error stop "zero parity"
    end subroutine opposite_parity

    subroutine state(index,occupations,couplings)
        integer, intent(in) :: index, occupations(7), couplings(7)
        csf_subshell_occupations(:,index) = int(occupations,int8)
        csf_subshell_quantum_codes(:,1,index) = int(mod(occupations,2),int8)
        csf_subshell_quantum_codes(:,3,index) = int(1+mod(occupations,2),int8)
        csf_angular_codes(:7,index) = int(couplings,int8)
        csf_angular_codes(csf_total_j_slot,index) = int(couplings(7),int8)
    end subroutine state

    subroutine reject(occupations)
        integer, intent(in) :: occupations(7)
        integer :: left(2), right(2)
        real(real64) :: values(max_orbitals,2)

        csf_subshell_occupations(:,3) = int(occupations,int8)
        call calculate_selected_tensors([1,1],1,3,allowed,left,right,values)
        if (allowed) error stop "Selected tensor accepted invalid occupations"
        if (check_one_electron_csf_pair(1,3) /= 0) error stop "invalid occupations"
        values = 1.0_real64
        call calculate_one_electron_tensors([1,1],[1,0],1,3,left,right,values)
        if (any(left /= 0) .or. any(right /= 0)) error stop "stale transfer"
        if (any(transfer(values,[0_int64]) /= 0)) error stop "stale output"
    end subroutine reject

    subroutine compare(bra,ket)
        integer, intent(in) :: bra,ket
        integer, parameter :: ranks(*) = [2,1,1,0,3,1,1], parity(*) = [1,-1,1,0,1,0,1]
        integer, parameter :: n = size(ranks)
        integer :: left(n), right(n), i, k, l, r, peel, core, chain
        integer :: indices(7), closed(7), jb(7), jk(7)
        real(real64) :: values(max_orbitals,n), single(max_orbitals)

        call prepare_csf_pair_quantum_numbers(bra,ket)
        peel = peel_orbital_count
        core = core_orbital_count
        chain = max(0,peel-1)
        indices(:peel) = peel_orbital_indices(:peel)
        closed(:core) = core_orbital_indices(:core)
        jb(:chain) = bra_intermediate_couplings(:chain)
        jk(:chain) = ket_intermediate_couplings(:chain)
        values = 1.0_real64
        call calculate_one_electron_tensors(ranks,parity,bra,ket,left,right,values)
        if (any([left(2),right(2)] /= 0) .or. any(transfer(values(:,2),[0_int64]) /= 0)) &
            error stop "parity rejection"
        if (any(transfer(values(:,3),[0_int64]) /= transfer(values(:,6),[0_int64]))) error stop "wildcard parity"
        if (any(transfer(values(:,1),[0_int64]) /= 0)) error stop "subshell triangle"
        if (bra == 1 .and. ket == 2) then
            if (abs(values(2,3)+1/sqrt(3.0_real64)) > 1.0e-12_real64 .or. &
                abs(values(4,3)-1/sqrt(3.0_real64)) > 1.0e-12_real64) error stop "distinct intermediate couplings"
        end if
        if (bra == 1 .and. ket == 3) then
            if (left(3) /= 1 .or. right(3) /= 2 .or. any(transfer(values(:,3),[0_int64]) /= 0)) &
                error stop "zero transfer"
        end if
        do i = 0,n
            if (i > 0) then
                k = n+1-i
                call calculate_one_electron_tensor_coefficients(ranks(k),parity(k),bra,ket,l,r,single)
                if (l /= left(k) .or. r /= right(k)) error stop "order-dependent orbitals"
                if (any(transfer(single,[0_int64]) /= transfer(values(:,k),[0_int64]))) error stop "rank order"
            end if
            if (peel /= peel_orbital_count .or. core /= core_orbital_count) error stop "shell counts"
            if (any(indices(:peel) /= peel_orbital_indices(:peel)) .or. any(closed(:core) /= core_orbital_indices(:core))) &
                error stop "shell order"
            if (any(jb(:chain) /= bra_intermediate_couplings(:chain)) .or. &
                any(jk(:chain) /= ket_intermediate_couplings(:chain))) error stop "coupling chain"
            if (any(bra_occupations(:7) /= csf_subshell_occupations(:,bra)) .or. &
                any(ket_occupations(:7) /= csf_subshell_occupations(:,ket))) error stop "occupations"
            if (any(bra_subshell_quantum_codes(:,:7) /= transpose(csf_subshell_quantum_codes(:,:,bra))) .or. &
                any(ket_subshell_quantum_codes(:,:7) /= transpose(csf_subshell_quantum_codes(:,:,ket)))) error stop "codes"
        end do
        block
            integer, parameter :: reverse_ranks(n) = ranks(n:1:-1), reverse_parity(n) = parity(n:1:-1)
            integer :: rl(n), rr(n)
            real(real64) :: reverse(max_orbitals,n)
            call calculate_one_electron_tensors(reverse_ranks,reverse_parity,bra,ket,rl,rr,reverse)
            if (any(left /= rl(n:1:-1)) .or. any(right /= rr(n:1:-1))) error stop "reverse orbitals"
            if (any(transfer(values,[0_int64]) /= transfer(reverse(:,n:1:-1),[0_int64]))) error stop "reverse ranks"
        end block
    end subroutine compare
end program tensor_pair_test
