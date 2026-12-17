module angular_solver_input
    use angular_reader, only: angular_dataset, angular_group
    use csf_descriptor_reader, only: descriptor_block_label
    use atomic_calculation_state, only: electron_count
    use first_order_csf_cutoffs, only: first_order_csf_cutoff
    use hamiltonian_symmetry_blocks, only: csf_counts_by_block, symmetry_block_count
    use mcp_file_metadata, only: max_mcp_file_multipole_rank
    use orbital_csf_basis, only: csf_count, orbital_count
    use rmcdhf_mcp_options, only: mcp_diagonal_only, mcp_first_order_perturbation
    implicit none (type, external)
    private
    public :: angular_input, install_angular_metadata, angular_group
    type(angular_dataset) :: angular_input
contains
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
            max_mcp_file_multipole_rank = h%max_multipole_rank
            mcp_diagonal_only = btest(h%interaction_flags,0)
            mcp_first_order_perturbation = btest(h%interaction_flags,1)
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
