module read_ci_mixing_coefficients_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: read_ci_mixing_coefficients
contains

    ! Read the requested eigenpairs for each symmetry block.
    subroutine read_ci_mixing_coefficients (block_labels, options)
        ! Module dependencies
        use solver_dimensions, only: davidson_options
        use atomic_calculation_state, only: selected_level_count
        use hamiltonian_symmetry_blocks, only: eigenvector_counts_by_block, &
            highest_selected_level_by_block, symmetry_block_count
        use block_level_selection, only: read_block_level_selection
        implicit none (type, external)

        ! Arguments
        type(davidson_options), intent(in) :: options
        character(len=8), intent(in) :: block_labels(*)

        ! Local declarations
        integer :: storage_status


        allocate(highest_selected_level_by_block(symmetry_block_count), stat=storage_status)
        if (storage_status /= 0) error stop "read_ci_mixing_coefficients: cannot allocate highest_selected_level_by_block"
        allocate(eigenvector_counts_by_block(symmetry_block_count), stat=storage_status)
        if (storage_status /= 0) error stop "read_ci_mixing_coefficients: cannot allocate eigenvector_counts_by_block"

        call read_block_level_selection(block_labels,options,.false.)
        if (sum(eigenvector_counts_by_block) /= selected_level_count) &
            stop "read_ci_mixing_coefficients: selected level count mismatch"
        return
    end subroutine read_ci_mixing_coefficients
end module read_ci_mixing_coefficients_interface
