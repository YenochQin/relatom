! Load the initial-state descriptor basis and retain its original orbital and block metadata.
module load_initial_transition_basis_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: load_initial_transition_basis
contains

    subroutine load_initial_transition_basis (initial_core_subshell_count,state_name)
        ! Module dependencies
        use csf_descriptor_reader, only: loaded_csf_basis_id
        use transition_basis_blocks, only: transition_csf_basis_ids
        use grasp_parameters,   only: max_orbitals
        use atomic_calculation_state, only: electron_count, initial_electron_count, left_electron_count
        use biorthogonal_orbital_sets, only: max_orbitals, initial_orbital_symmetry_labels, initial_csf_count, &
            initial_orbital_count, initial_orbital_principal_n, initial_orbital_kappa, initial_orbital_l, initial_orbital_two_j
        use orbital_csf_basis, only: csf_count, csf_subshell_occupations, left_occupations, max_orbitals, left_kappa, &
            left_csf_count, left_orbital_labels, left_principal_n, left_orbital_count, orbital_count, orbital_kappa, &
            orbital_l, orbital_principal_n, orbital_symmetry_labels, orbital_two_j
        use csf_coupling_data, only: csf_angular_codes, csf_subshell_quantum_codes, left_angular_codes, &
            left_subshell_quantum_codes, csf_angular_code_count
        use csf_quantum_queries, only: csf_occupation
        use csf_full_basis_reader, only: load_csf_basis
        use csf_basis_blocks, only: basis_block_count, cumulative_csf_counts
        use transition_basis_blocks, only: initial_transition_block_count, initial_cumulative_csf_counts
        implicit none (type, external)

        ! Arguments
        integer :: orbital_index
        integer :: initial_core_subshell_count
        character(*), intent(in) :: state_name

        ! Local declarations
        integer :: initial_csf_index, subshell_index, io_status, core_subshell_count
        ! Request the angular records required for merging and evaluating the two bases.
        call load_csf_basis(trim(state_name),core_subshell_count,io_status,spin_angular=.true.)
        if (io_status /= 0) error stop "Transition descriptor load failed"
        if (basis_block_count > size(initial_cumulative_csf_counts)) error stop "Transition block capacity exceeded"
        initial_transition_block_count=basis_block_count
        initial_cumulative_csf_counts=0
        initial_cumulative_csf_counts(:basis_block_count)=cumulative_csf_counts(:basis_block_count)
        ! Keep the closed-core count from the descriptor basis.
        initial_core_subshell_count = core_subshell_count
        ! Save the initial CSFs in the left-basis arrays before loading the final descriptors.
        left_electron_count = electron_count
        initial_electron_count = electron_count
        left_csf_count = csf_count
        left_orbital_count = orbital_count
        allocate(left_occupations(max_orbitals, csf_count))
        allocate(left_subshell_quantum_codes(max_orbitals,3,csf_count))
        allocate(left_angular_codes(csf_angular_code_count, csf_count))
        do initial_csf_index = 1,csf_count
            do subshell_index = 1,max_orbitals
                left_occupations(subshell_index,initial_csf_index) = csf_subshell_occupations(subshell_index,initial_csf_index)
                left_subshell_quantum_codes(subshell_index,1,initial_csf_index) = csf_subshell_quantum_codes(subshell_index,1, &
                    initial_csf_index)
                left_subshell_quantum_codes(subshell_index,2,initial_csf_index) = csf_subshell_quantum_codes(subshell_index,2, &
                    initial_csf_index)
                left_subshell_quantum_codes(subshell_index,3,initial_csf_index) = csf_subshell_quantum_codes(subshell_index,3, &
                    initial_csf_index)
            end do
        end do
        left_angular_codes(:,:) = csf_angular_codes
        initial_orbital_count=orbital_count
        initial_csf_count=csf_count
        do orbital_index = 1,orbital_count
            initial_orbital_symmetry_labels(orbital_index) = orbital_symmetry_labels(orbital_index)
            initial_orbital_principal_n(orbital_index) = orbital_principal_n(orbital_index)
            initial_orbital_kappa(orbital_index) = orbital_kappa(orbital_index)
            initial_orbital_l(orbital_index) = orbital_l(orbital_index)
            initial_orbital_two_j(orbital_index) = orbital_two_j(orbital_index)
            left_principal_n(orbital_index) = orbital_principal_n(orbital_index)
            left_kappa(orbital_index) = orbital_kappa(orbital_index)
            left_orbital_labels(orbital_index) = orbital_symmetry_labels(orbital_index)
        end do
        ! Release the active CSF arrays for the next descriptor load.
        deallocate(csf_subshell_occupations)
        deallocate(csf_subshell_quantum_codes)
        deallocate(csf_angular_codes)

        transition_csf_basis_ids(1) = loaded_csf_basis_id
        return
    end subroutine load_initial_transition_basis
end module load_initial_transition_basis_interface
