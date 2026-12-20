program isotope_direct_blocks_test
    use, intrinsic :: iso_fortran_env, only: int8
    use csf_coupling_data, only: csf_angular_codes, csf_angular_code_count, csf_total_j_slot, csf_parity_slot
    use csf_quantum_queries, only: csf_total_j_code, csf_parity_code
    use isotope_direct_blocks, only: isotope_direct_block_view
    use orbital_csf_basis, only: csf_count
    use selected_level_indices, only: active_level_count
    use transition_basis_blocks, only: cumulative_csf_counts, transition_block_count
    implicit none (type, external)

    type(isotope_direct_block_view) :: view

    csf_count = 7
    active_level_count = 5
    allocate(csf_angular_codes(csf_angular_code_count,csf_count))
    csf_angular_codes = 0_int8
    csf_angular_codes(csf_total_j_slot,:) = 1_int8
    csf_angular_codes(csf_parity_slot,:) = 1_int8

    transition_block_count = 1
    cumulative_csf_counts(1) = csf_count
    call verify([5], .true., 28)

    ! The stride can skip several short blocks between two columns on a rank.
    transition_block_count = 4
    cumulative_csf_counts(:4) = [2, 3, 4, 7]
    csf_angular_codes(csf_parity_slot,3) = -1_int8
    csf_angular_codes(csf_total_j_slot,4) = 3_int8
    csf_angular_codes(csf_total_j_slot,5:7) = 5_int8
    call verify([2, 3, 4, 5], .true., 11)

    ! Both non-adjacent and adjacent repeated symmetries require the full scan.
    csf_angular_codes(csf_total_j_slot,5:7) = 1_int8
    call verify([2, 3, 4, 5], .false., 28)
    csf_angular_codes(csf_total_j_slot,5:7) = 5_int8
    csf_angular_codes(csf_parity_slot,3) = 1_int8
    call verify([2, 3, 4, 5], .false., 28)

    ! The view cannot be enabled when metadata disagrees with the loaded sizes.
    csf_angular_codes(csf_parity_slot,3) = -1_int8
    call view%initialize([2, 3, 4, 6])
    if (view%block_count /= 0) error stop "unexpected total level count"
    call view%initialize([2, 3, 3, 5])
    if (view%block_count /= 0) error stop "unexpected empty level range"
    cumulative_csf_counts(:4) = [2, 2, 4, 7]
    call view%initialize([1, 2, 4, 5])
    if (view%block_count /= 0) error stop "unexpected empty CSF block"
contains
    subroutine verify(level_ends, enabled, expected_candidate_count)
        integer, intent(in) :: level_ends(:), expected_candidate_count
        logical, intent(in) :: enabled
        integer :: processes, rank, column, row, reference_row, block, last_row, level_range(2)
        integer :: candidate_count, expected_block, expected_first_level
        logical :: limit_levels

        call view%initialize(level_ends)
        if ((view%block_count > 0) .neqv. enabled) error stop "wrong block mode"
        do processes = 1, csf_count+2
            candidate_count = 0
            do rank = 0, processes-1
                block = 1
                limit_levels = mod(rank,2) == 0
                view%limit_levels = limit_levels
                do column = rank+1, csf_count, processes
                    call view%column_bounds(column, block, last_row, level_range)
                    candidate_count = candidate_count + last_row-column+1
                    if (enabled .and. limit_levels) then
                        expected_block = count(cumulative_csf_counts(:transition_block_count) < column) + 1
                        expected_first_level = 1
                        if (expected_block > 1) expected_first_level = level_ends(expected_block-1) + 1
                        if (any(level_range /= [expected_first_level, level_ends(expected_block)])) &
                            error stop "wrong level indices"
                    else
                        if (any(level_range /= [1, active_level_count])) error stop "expected the full level range"
                    end if

                    reference_row = column
                    do row = column, last_row
                        if (.not. enabled .and. .not. same_symmetry(column,row)) cycle
                        do while (reference_row < csf_count)
                            if (same_symmetry(column,reference_row)) exit
                            reference_row = reference_row + 1
                        end do
                        if (row /= reference_row .or. .not. same_symmetry(column,reference_row)) &
                            error stop "wrong ordered CSF pair"
                        reference_row = reference_row + 1
                    end do
                    do row = reference_row, csf_count
                        if (same_symmetry(column,row)) error stop "missing CSF pair"
                    end do
                end do
            end do
            if (candidate_count /= expected_candidate_count) error stop "wrong candidate count"
        end do
    end subroutine verify

    logical function same_symmetry(column, row)
        integer, intent(in) :: column, row
        same_symmetry = csf_total_j_code(column) == csf_total_j_code(row) .and. &
            csf_parity_code(column) == csf_parity_code(row)
    end function same_symmetry
end program isotope_direct_blocks_test
