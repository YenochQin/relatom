! Merge the two loaded CSF bases and report any incompatibility with both state names.
module merge_transition_basis_records_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: merge_transition_basis_records
contains

    subroutine merge_transition_basis_records(state_path_prefixes, initial_core_subshell_count, final_core_subshell_count, &
        initial_pool, final_pool, merged_pool)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: error_unit
        use csf_basis_merging, only: csf_basis_merge_plan, prepare_csf_basis_merge, remap_csf_descriptors, install_merged_basis
        use mpi_csf_collectives, only: require_collective_success
        use mpi_shared_csf_descriptors, only: shared_csf_pool
        use mpi_state, only: mpi_rank
        implicit none (type, external)

        ! Arguments
        character(*), intent(in) :: state_path_prefixes(2)
        integer, intent(in) :: initial_core_subshell_count, final_core_subshell_count
        type(shared_csf_pool), asynchronous, intent(in) :: initial_pool, final_pool
        type(shared_csf_pool), asynchronous, intent(inout) :: merged_pool

        ! Local declarations
        type(csf_basis_merge_plan) :: plan
        integer :: merge_status, initial_csf_count
        character(len=256) :: merge_message
        call prepare_csf_basis_merge(initial_core_subshell_count,final_core_subshell_count,plan,merge_status,merge_message)
        if (merge_status /= 0 .and. mpi_rank == 0) write(error_unit,*) "CSF descriptor merge ",trim(state_path_prefixes(1))," / ", &
            & trim(state_path_prefixes(2)),": ",trim(merge_message)
        call require_collective_success(merge_status)
        call merged_pool%allocate(plan%csf_count)
        initial_csf_count = initial_pool%csf_count
        if (mpi_rank == 0) then
            call remap_csf_descriptors(plan%left_orbital_map(:plan%orbital_count), initial_pool%occupations, &
                initial_pool%subshell_codes, initial_pool%angular_codes, merged_pool%occupations(:,:initial_csf_count), &
                merged_pool%subshell_codes(:,:,:initial_csf_count), merged_pool%angular_codes(:,:initial_csf_count))
            call remap_csf_descriptors(plan%right_orbital_map(:plan%orbital_count), final_pool%occupations, &
                final_pool%subshell_codes, final_pool%angular_codes, merged_pool%occupations(:,initial_csf_count+1:), &
                merged_pool%subshell_codes(:,:,initial_csf_count+1:), merged_pool%angular_codes(:,initial_csf_count+1:))
        end if
        merged_pool%basis_ids = [initial_pool%basis_ids(1), final_pool%basis_ids(1)]
        merged_pool%block_ends = [initial_pool%block_ends, initial_csf_count + final_pool%block_ends]
        call merged_pool%publish()
        call install_merged_basis(plan)
        call merged_pool%bind()
    end subroutine merge_transition_basis_records
end module merge_transition_basis_records_interface
