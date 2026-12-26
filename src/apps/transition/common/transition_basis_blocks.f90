! Keep the two transition bases separate while loading and contracting their blocks.
module transition_basis_blocks
    implicit none (type, external)

    character(64) :: transition_csf_basis_ids(2) = ""
    integer :: initial_transition_block_count
    integer :: final_transition_block_count
    integer :: initial_cumulative_csf_counts(10)
    integer :: final_cumulative_csf_counts(10)
end module transition_basis_blocks
