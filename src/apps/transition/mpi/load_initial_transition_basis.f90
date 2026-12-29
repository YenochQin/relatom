! Load the initial-state descriptor basis and retain its original orbital and block metadata.
module load_initial_transition_basis_interface
    use input_error_handling, only: fail_file_io
    implicit none (type, external)

    ! Module interface
    private
    public :: load_initial_transition_basis
contains

    subroutine load_initial_transition_basis (initial_core_subshell_count,state_path_prefix,pool)
        ! Module dependencies
        use transition_basis_blocks, only: transition_csf_basis_ids
        use atomic_calculation_state, only: electron_count, initial_electron_count, left_electron_count
        use biorthogonal_orbital_sets, only: initial_orbital_symmetry_labels, initial_csf_count, &
            initial_orbital_count, initial_orbital_principal_n, initial_orbital_kappa, initial_orbital_l, initial_orbital_two_j
        use orbital_csf_basis, only: csf_count, left_kappa, &
            left_csf_count, left_orbital_labels, left_principal_n, left_orbital_count, orbital_count, orbital_kappa, &
            orbital_l, orbital_principal_n, orbital_symmetry_labels, orbital_two_j
        use mpi_csf_basis_input, only: load_csf_basis_mpi
        use mpi_shared_csf_descriptors, only: shared_csf_pool
        use csf_basis_blocks, only: basis_block_count, cumulative_csf_counts
        use transition_basis_blocks, only: initial_transition_block_count, initial_cumulative_csf_counts
        implicit none (type, external)

        ! Arguments
        integer :: initial_core_subshell_count
        character(*), intent(in) :: state_path_prefix
        type(shared_csf_pool), asynchronous, intent(inout) :: pool

        ! Local declarations
        integer :: orbital_index
        ! Load the initial V3 descriptor pair before loading the final state.
        call load_csf_basis_mpi(trim(state_path_prefix),initial_core_subshell_count,pool)
        if (basis_block_count > size(initial_cumulative_csf_counts)) &
            call fail_file_io("Load initial basis",1,"Transition block capacity exceeded")
        initial_transition_block_count=basis_block_count
        initial_cumulative_csf_counts=0
        initial_cumulative_csf_counts(:basis_block_count)=cumulative_csf_counts(:basis_block_count)
        ! Preserve the initial metadata before reading the final state.
        left_electron_count = electron_count
        initial_electron_count = electron_count
        left_csf_count = csf_count
        left_orbital_count = orbital_count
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
        transition_csf_basis_ids(1) = pool%basis_ids(1)
        return
    end subroutine load_initial_transition_basis
end module load_initial_transition_basis_interface
