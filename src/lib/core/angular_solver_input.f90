module angular_solver_input
    use angular_reader, only: angular_dataset, angular_group
    use csf_descriptor_reader, only: descriptor_block_label
    use atomic_calculation_state, only: electron_count
    use first_order_csf_cutoffs, only: first_order_csf_cutoff
    use hamiltonian_symmetry_blocks, only: csf_counts_by_block, symmetry_block_count
    use orbital_csf_basis, only: csf_count, orbital_count
    implicit none (type, external)
    private
    public :: angular_input, install_angular_metadata, angular_group
    public :: mcp_diagonal_only, mcp_first_order_perturbation
    type(angular_dataset) :: angular_input
contains
    ! Query the validated header of the active input, including on non-root ranks.
    logical function mcp_diagonal_only()
        use angular_sparse_storage, only: sparse_interaction_diagonal_only
        mcp_diagonal_only = iand(angular_input%file%header%interaction_flags, sparse_interaction_diagonal_only) /= 0
    end function mcp_diagonal_only

    logical function mcp_first_order_perturbation()
        use angular_sparse_storage, only: sparse_interaction_first_order
        mcp_first_order_perturbation = iand(angular_input%file%header%interaction_flags, sparse_interaction_first_order) /= 0
    end function mcp_first_order_perturbation

    subroutine install_angular_metadata(core,labels)
        integer, intent(out) :: core
        character(8), intent(out) :: labels(:)
        integer :: i
        associate(h=>angular_input%file%header,b=>angular_input%file%blocks)
            core = int(h%core_subshell_count)
            electron_count = int(h%electron_count)
            orbital_count = int(h%orbital_count)
            csf_count = int(h%csf_count)
            symmetry_block_count = int(h%block_count)
            first_order_csf_cutoff = int(b(1)%cutoff)
            allocate(csf_counts_by_block(0:symmetry_block_count))
            csf_counts_by_block(0) = 0
            csf_counts_by_block(1:) = int(b%csf_count)
            labels = ""
            do i = 1, symmetry_block_count
                labels(i) = descriptor_block_label(b(i)%two_j,b(i)%parity)
            end do
        end associate
    end subroutine
end module angular_solver_input
