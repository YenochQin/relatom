! Synthetic columns exercise grouping independently of the LS transformation.
program configurations
    use iso_fortran_env, only: int8, int64
    use, intrinsic :: ieee_arithmetic, only: ieee_support_rounding, ieee_get_rounding_mode, ieee_set_rounding_mode, &
        ieee_round_type, ieee_down
    use jj2lsj_configurations, only: configuration_groups, index_configurations, row_candidates, prepare_candidates
    use jj2lsj_conversion, only: build_ls_basis, asf_set_ls, release_ls_expansion
    use orbital_csf_basis, only: csf_count, csf_subshell_occupations, orbital_count, orbital_principal_n, orbital_kappa
    use csf_coupling_data, only: csf_angular_codes, csf_total_j_slot, csf_parity_slot, csf_angular_code_count
    use csf_pair_angular_state, only: core_orbital_count
    use atomic_calculation_state, only: electron_count
    use selected_level_indices, only: active_level_count
    implicit none (type, external)

    integer, parameter :: n = 64
    integer(int64), parameter :: room = huge(0_int64)
    integer :: columns(n), representatives(n), group_count, i
    type(configuration_groups) :: groups
    type(row_candidates), target :: candidates
    type(ieee_round_type) :: saved_rounding
    integer, target :: retained(6)
    integer, pointer :: selected(:)

    csf_count = n
    allocate(csf_subshell_occupations(4,n), csf_angular_codes(csf_angular_code_count,n))
    csf_angular_codes = 0
    csf_angular_codes(csf_total_j_slot,:) = 1
    csf_angular_codes(csf_parity_slot,:) = 1
    csf_subshell_occupations = 0
    columns = [(i, i=1,n)]

    ! With two buckets and one open shell these distinct keys hit the same chain.
    csf_subshell_occupations(2,2) = 2
    call index_configurations([1,2], [1,2], 2, 1, room, representatives, group_count, groups)
    if (groups%probes /= 1 .or. group_count /= 2) error stop "Hash collision merged different occupations"

    ! Two partners map to one shell. Core differences do not split the group, but
    ! both the core and the open-shell occupation must come from the first member.
    csf_subshell_occupations(:,2) = [integer(int8) :: 2,1,1,0]
    csf_subshell_occupations(:,4) = [integer(int8) :: 2,0,0,2]
    csf_subshell_occupations(:,7) = [integer(int8) :: 1,2,0,0]
    csf_subshell_occupations(:,8) = csf_subshell_occupations(:,4)
    csf_subshell_occupations(:,9:10) = spread(csf_subshell_occupations(:,2),2,2)
    csf_angular_codes(csf_total_j_slot,9) = 3
    csf_angular_codes(csf_parity_slot,10) = -1
    call index_configurations([2,4,7,8,9,10], [1,2,2,3], 3, 1, room, representatives, group_count, groups)
    if (group_count /= 4 .or. any(representatives(:4) /= [2,4,9,10])) error stop "Representative order"
    if (any(groups%occupation(:,1) /= [2,2,0])) error stop "Full representative occupation"
    if (any(groups%column_group /= [1,2,1,2,3,4])) error stop "Group assignment"
    if (any(groups%member_offset /= [0,2,4,5,6])) error stop "Group offsets"
    if (any(groups%members /= [2,7,4,8,9,10])) error stop "Member order"

    ! A zero-row group still owns columns. A shared first occupied shell after
    ! the first peel shell disallows pruning even when the later shells differ.
    retained = [2,4,7,8,9,10]
    groups = configuration_groups()
    allocate(groups%occupation(5,5), groups%row_offset(0:5), groups%member_offset(0:5))
    allocate(groups%column_group(6), groups%members(6))
    groups%members = [2,7,4,8,9,10]
    groups%member_offset = [0,2,3,4,5,6]
    groups%row_offset = [0,2,2,3,4,5]
    groups%occupation(:,1) = [2,1,0,1,0]
    groups%occupation(:,2) = [2,1,1,0,0]
    groups%occupation(:,3) = [2,0,1,0,1]
    groups%occupation(:,4) = [2,1,0,0,1]
    groups%occupation(:,5) = [2,2,0,0,0]
    call prepare_candidates(groups, 2, candidates)
    if (.not. allocated(candidates%restricted)) error stop "Missing restricted groups"
    if (any(candidates%restricted .neqv. [.true.,.false.,.false.,.true.,.false.])) error stop "Unsafe group"
    call candidates%select_columns(2, retained, selected)
    if (size(selected) /= 2) error stop "Missing member range"
    if (any(selected /= [2,7])) error stop "Unstable candidate order"
    call candidates%select_columns(3, retained, selected)
    if (.not. associated(selected, retained)) error stop "Shared prefix must keep all columns"
    call candidates%select_columns(4, retained, selected)
    if (size(selected) /= 1) error stop "Wrong group after empty range"
    if (selected(1) /= 9) error stop "Wrong global column"
    call candidates%select_columns(5, retained, selected)
    if (.not. associated(selected, retained)) error stop "Nontrivial first factor must keep all columns"

    if (ieee_support_rounding(ieee_down)) then
        call ieee_get_rounding_mode(saved_rounding)
        call ieee_set_rounding_mode(ieee_down)
        call candidates%select_columns(2, retained, selected)
        call ieee_set_rounding_mode(saved_rounding)
        if (.not. associated(selected, retained)) error stop "Directed rounding needs full summation"
    end if

    ! Every column distinct, crossing two capacity boundaries.
    csf_angular_codes(csf_total_j_slot,:) = 1
    csf_angular_codes(csf_parity_slot,:) = 1
    do i = 1,n
        csf_subshell_occupations(1:2,i) = int([mod(i-1,8),(i-1)/8],int8)
    end do
    call index_configurations(columns, [1,2], 2, 0, room, representatives, group_count, groups)
    if (group_count /= n .or. any(representatives /= columns)) error stop "Group growth"
    if (any(groups%occupation /= csf_subshell_occupations(:2,:))) error stop "Lost keys during growth"
    if (any(groups%member_offset /= [(i, i=0,n)])) error stop "Singleton offsets"
    ! Initial allocation fits but the old and new key arrays cannot coexist.
    call index_configurations(columns, [1,2], 2, 0, 1000_int64, representatives, group_count, groups)
    if (group_count /= 0 .or. allocated(groups%occupation) .or. allocated(groups%members)) error stop "Partial index"
    csf_subshell_occupations = 0
    call index_configurations(columns, [1,2], 2, 2, room, representatives, group_count, groups)
    if (group_count /= 1 .or. any(groups%members /= columns)) error stop "All closed shells"

    ! Closed 1s core and a single 2s electron. The first synthetic symmetry has
    ! no compatible LS row. The second must start at the very first row.
    orbital_count = 2
    core_orbital_count = 1
    electron_count = 3
    orbital_principal_n(:2) = [1,2]
    orbital_kappa(:2) = -1
    csf_subshell_occupations(1:2,1) = [integer(int8) :: 2,1]
    csf_subshell_occupations(1:2,2) = [integer(int8) :: 2,1]
    csf_angular_codes(csf_total_j_slot,1:2) = [integer(int8) :: 4,2]
    active_level_count = 0
    do i = 1,2
        if (i == 1) then
            call build_ls_basis([1,2])
        else
            call build_ls_basis([1,2], 0_int64)
        end if
        if (asf_set_ls%csf_set_ls%ls_csf_count /= 1) error stop "Empty group row count"
        if (asf_set_ls%csf_set_ls%csf(1)%two_j /= 1) error stop "Wrong representative symmetry"
        if (any(asf_set_ls%csf_set_ls%csf(1)%occupation /= [2,1])) error stop "Core or s occupation"
        allocate(asf_set_ls%asf(0))
        call release_ls_expansion(asf_set_ls)
    end do
end program configurations
