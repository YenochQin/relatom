! Bounds for the scalar-operator direct traversal of a validated V3 basis.
module isotope_direct_blocks
    use csf_quantum_queries, only: csf_total_j_code, csf_parity_code
    use orbital_csf_basis, only: csf_count
    use selected_level_indices, only: active_level_count
    use transition_basis_blocks, only: cumulative_csf_counts, transition_block_count
    implicit none (type, external)
    private
    public :: isotope_direct_block_view

    type :: isotope_direct_block_view
        integer :: block_count = 0
        integer :: level_ends(size(cumulative_csf_counts)) = 0
        logical :: limit_levels = .false.
    contains
        procedure :: initialize
        procedure :: column_bounds
    end type isotope_direct_block_view
contains
    subroutine initialize(view, mixing_level_ends)
        class(isotope_direct_block_view), intent(out) :: view
        integer, intent(in) :: mixing_level_ends(:)

        integer :: block, first_csf, previous_csf_end, previous_level_end, block_count
        integer :: j_codes(size(cumulative_csf_counts)), parities(size(cumulative_csf_counts))

        block_count = transition_block_count
        if (block_count < 1 .or. block_count > min(size(cumulative_csf_counts),size(mixing_level_ends))) return
        if (cumulative_csf_counts(block_count) /= csf_count .or. mixing_level_ends(block_count) /= active_level_count) return

        previous_csf_end = 0
        previous_level_end = 0
        do block = 1, block_count
            if (cumulative_csf_counts(block) <= previous_csf_end .or. cumulative_csf_counts(block) > csf_count) return
            if (mixing_level_ends(block) <= previous_level_end .or. mixing_level_ends(block) > active_level_count) return
            if (mixing_level_ends(block)-previous_level_end > cumulative_csf_counts(block)-previous_csf_end) return

            ! The V3 reader checks every row against its block symmetry, and the
            ! mixing reader matches its directory to these same CSF blocks.
            first_csf = previous_csf_end + 1
            j_codes(block) = csf_total_j_code(first_csf)
            parities(block) = csf_parity_code(first_csf)
            if (any(j_codes(:block-1) == j_codes(block) .and. parities(:block-1) == parities(block))) return
            previous_csf_end = cumulative_csf_counts(block)
            previous_level_end = mixing_level_ends(block)
        end do

        view%block_count = block_count
        view%level_ends(:block_count) = mixing_level_ends(:block_count)
    end subroutine initialize

    ! Each traversal starts at block one and visits its global columns in order.
    subroutine column_bounds(view, column, block, last_row, level_range)
        class(isotope_direct_block_view), intent(in) :: view
        integer, intent(in) :: column
        integer, intent(inout) :: block
        integer, intent(out) :: last_row, level_range(2)

        last_row = csf_count
        level_range = [1, active_level_count]
        if (view%block_count == 0) return

        do while (column > cumulative_csf_counts(block))
            block = block + 1
        end do
        last_row = cumulative_csf_counts(block)
        if (view%limit_levels) then
            if (block > 1) level_range(1) = view%level_ends(block-1) + 1
            level_range(2) = view%level_ends(block)
        end if
    end subroutine column_bounds
end module isotope_direct_blocks
