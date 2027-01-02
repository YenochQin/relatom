! Check the descriptor limit on each side and the merged-space offset independently.
program transition_directory
    use iso_fortran_env, only: int8
    use transition_basis_blocks, only: transition_csf_basis_ids, initial_transition_block_count, &
        final_transition_block_count, initial_cumulative_csf_counts, final_cumulative_csf_counts, &
        block_directory, multipole_run, build_directory, select_blocks, active, forbidden, excluded_by_option
    use transition_multipoles, only: parse_requests, set_requests, requests, max_requests
    use mixing_file_format, only: mixing_file
    use atomic_calculation_state, only: initial_electron_count, final_electron_count
    use biorthogonal_orbital_sets, only: initial_orbital_count, final_orbital_count, initial_csf_count, final_csf_count
    use orbital_csf_basis, only: csf_count
    use csf_coupling_data, only: csf_angular_codes, csf_angular_code_count, csf_total_j_slot, csf_parity_slot
    implicit none (type, external)
    type(mixing_file) :: left, right
    type(block_directory) :: blocks
    type(multipole_run) :: run
    integer :: i, codes(max_requests), n
    character(16) :: mode

    call parse_requests("M1,E2;E1 M1 M2 E3 M3 E4 M4 E5 M5 E6 M6 E7 M7 E8 M8 E9 M9",codes,n)
    if (n /= 18 .or. any(codes(:4) /= [1,2,-1,-2])) error stop "request order"
    call parse_requests(repeat(" ",254)//"E9",codes,n)
    if (n /= 1 .or. codes(1) /= -9) error stop "last token"
    call parse_requests("E1;M1,M0",codes,n)
    if (n /= 0 .or. any(codes /= 0)) error stop "invalid suffix retained a prefix"
    do i = 255,768
        call parse_requests(repeat(" ",i-2)//"E1",codes,n)
        if (n /= 1 .or. codes(1) /= -1) error stop "token on record boundary"
    end do
    call parse_requests("E1;M1,E2",codes,n)
    call set_requests(codes(:n),[0,1,1])

    initial_transition_block_count = 10
    final_transition_block_count = 10
    initial_cumulative_csf_counts = [(2*i,i=1,10)]
    final_cumulative_csf_counts = [(i,i=1,10)]
    transition_csf_basis_ids = [repeat("a",64),repeat("b",64)]
    initial_electron_count = 2
    final_electron_count = 2
    initial_orbital_count = 6
    final_orbital_count = 4
    initial_csf_count = 20
    final_csf_count = 10
    csf_count = 30
    allocate(csf_angular_codes(csf_angular_code_count,csf_count))
    left%electron_count = 2
    left%orbital_count = 6
    left%csf_count = 20
    left%block_count = 10
    left%basis_id = transition_csf_basis_ids(1)
    allocate(left%block_directory(6,10))
    right = left
    right%orbital_count = 4
    right%csf_count = 10
    right%basis_id = transition_csf_basis_ids(2)
    do i = 1,10
        left%block_directory(:,i) = [2*i,1,2,1,i-1,0]
        right%block_directory(:,i) = [2*i,1,1,1,i-1,0]
        csf_angular_codes(csf_total_j_slot,2*i-1:2*i) = int(2*i+1,int8)
        csf_angular_codes(csf_total_j_slot,20+i) = int(2*i+1,int8)
    end do
    csf_angular_codes(csf_parity_slot,:) = 1
    call get_command_argument(1,mode)
    select case (mode)
    case ("empty")
        initial_transition_block_count = 0
    case ("excess")
        final_transition_block_count = 11
    case ("csfs")
        final_csf_count = 0
    case ("decreasing")
        initial_cumulative_csf_counts(2) = -huge(0)
    case ("truncated")
        deallocate(right%block_directory)
        allocate(right%block_directory(6,9))
    case ("interior")
        csf_angular_codes(csf_total_j_slot,2) = 5
    case ("partition")
        initial_cumulative_csf_counts(1) = 1
    case ("count")
        right%block_count = 9
    case ("digest")
        right%basis_id = left%basis_id
    end select
    call build_directory(left,right,blocks)
    if (len_trim(mode) > 0) error stop "invalid directory accepted"
    if (left%current_block_index /= 0 .or. right%current_block_index /= 0) error stop "cursor"
    if (blocks%initial(10)%last /= 20 .or. blocks%final(1)%first /= 21 .or. &
        blocks%final(10)%last /= 30 .or. blocks%final(10)%j_code /= 21) error stop "merged bounds"
    call select_blocks(requests(1),blocks,run)
    if (run%selection /= forbidden .or. any(run%allowed)) error stop "parity"
    call select_blocks(requests(2),blocks,run)
    if (run%selection /= active .or. count(run%allowed) /= 18) error stop "M1 triangle"
    call select_blocks(requests(3),blocks,run)
    if (run%selection /= active .or. count(run%allowed) /= 34) error stop "E2 triangle"
    blocks%initial%j_code = 3
    blocks%final%j_code = 3
    call select_blocks(requests(3),blocks,run)
    if (run%selection /= excluded_by_option .or. any(run%allowed)) error stop "equal J"
end program transition_directory
