! Load the final-state descriptor basis and retain its original orbital and block metadata.
module load_final_transition_basis_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: load_final_transition_basis
contains

    subroutine load_final_transition_basis(final_core_subshell_count, state_name)
        ! Module dependencies
        use csf_descriptor_reader, only: loaded_csf_basis_id
        use transition_basis_blocks, only: transition_csf_basis_ids
        use atomic_calculation_state, only: electron_count, final_electron_count
        use orbital_csf_basis, only: csf_count, orbital_count, orbital_kappa, orbital_l, orbital_principal_n, &
            orbital_symmetry_labels, orbital_two_j
        use biorthogonal_orbital_sets, only: final_orbital_symmetry_labels, final_csf_count, final_orbital_count, &
            final_orbital_principal_n, final_orbital_kappa, final_orbital_l, final_orbital_two_j

        use csf_full_basis_reader, only: load_csf_basis
        use csf_basis_blocks, only: basis_block_count, cumulative_csf_counts
        use transition_basis_blocks, only: final_transition_block_count, final_cumulative_csf_counts
        implicit none (type, external)

        ! Arguments
        integer , intent(out) :: final_core_subshell_count
        character(*), intent(in) :: state_name

        ! Local declarations
        integer :: io_status, ncorer
        ! Keep the final CSFs in the active arrays for the common-basis merge.
        call load_csf_basis(trim(state_name),ncorer,io_status,spin_angular=.true.)
        if (io_status /= 0) error stop "Transition descriptor load failed"
        if (basis_block_count > size(final_cumulative_csf_counts)) error stop "Transition block capacity exceeded"
        final_transition_block_count=basis_block_count
        final_cumulative_csf_counts=0
        final_cumulative_csf_counts(:basis_block_count)=cumulative_csf_counts(:basis_block_count)
        ! Keep the closed-core count from the descriptor basis.
        final_core_subshell_count = ncorer
        final_electron_count = electron_count
        final_orbital_count = orbital_count
        final_csf_count = csf_count
        final_orbital_symmetry_labels(:orbital_count) = orbital_symmetry_labels(:orbital_count)
        final_orbital_principal_n(:orbital_count) = orbital_principal_n(:orbital_count)
        final_orbital_kappa(:orbital_count) = orbital_kappa(:orbital_count)
        final_orbital_l(:orbital_count) = orbital_l(:orbital_count)
        final_orbital_two_j(:orbital_count) = orbital_two_j(:orbital_count)
        transition_csf_basis_ids(2) = loaded_csf_basis_id
        return
    end subroutine load_final_transition_basis
end module load_final_transition_basis_interface
