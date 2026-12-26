! Align the initial and final descriptor bases in memory for transition matrix elements.
module merge_transition_csf_bases_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: merge_transition_csf_bases
contains

    subroutine merge_transition_csf_bases(state_path_prefixes, merged_pool)
        ! Module dependencies

        ! Procedure interfaces
        use load_initial_transition_basis_interface, only: load_initial_transition_basis
        use load_final_transition_basis_interface, only: load_final_transition_basis
        use merge_transition_basis_records_interface, only: merge_transition_basis_records
        use mpi_shared_csf_descriptors, only: shared_csf_pool
        implicit none (type, external)

        ! Arguments
        character(*), intent(in) :: state_path_prefixes(2)
        type(shared_csf_pool), asynchronous, intent(inout) :: merged_pool

        ! Local declarations
        integer :: initial_core_subshell_count, final_core_subshell_count
        type(shared_csf_pool), asynchronous :: initial_pool, final_pool

        ! Load the initial-state CSF descriptors.
        call load_initial_transition_basis (initial_core_subshell_count, state_path_prefixes(1), initial_pool)
        ! Load the final-state CSF descriptors.
        call load_final_transition_basis (final_core_subshell_count, state_path_prefixes(2), final_pool)
        ! Merge the two orbital orders and remap the CSF records in memory.
        call merge_transition_basis_records(state_path_prefixes, initial_core_subshell_count, final_core_subshell_count, &
            initial_pool, final_pool, merged_pool)
        call initial_pool%release()
        call final_pool%release()

        return
    end subroutine merge_transition_csf_bases
end module merge_transition_csf_bases_interface
