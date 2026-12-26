! Load descriptor data for the application's CSF basis and check its block metadata.
module load_csf_basis_data_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: load_csf_basis_data
contains

    subroutine load_csf_basis_data(descriptor_path, expected_core_count, core_subshell_count, block_labels)
        ! Module dependencies
        use rmcdhf_csf_input, only: load_rmcdhf_descriptors
        use angular_solver_input, only: angular_input
        use hamiltonian_symmetry_blocks, only: symmetry_block_count
        implicit none (type, external)

        ! Arguments
        character(len=*), intent(in) :: descriptor_path
        integer, intent(in) :: expected_core_count
        integer, intent(out) :: core_subshell_count
        character(len=8) :: block_labels(*)

        ! Local declarations
        integer :: descriptor_status
        call load_rmcdhf_descriptors(descriptor_path, expected_core_count, core_subshell_count, &
            block_labels(:symmetry_block_count), &
            & descriptor_status,angular_input%basis_id)
        if (descriptor_status /= 0) error stop "RMCDHF descriptor input failed"
    end subroutine load_csf_basis_data
end module load_csf_basis_data_interface
