module read_ci_mixing_coefficients_mpi_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: read_ci_mixing_coefficients_mpi
contains

    ! Read the requested eigenpairs for each symmetry block.
    subroutine read_ci_mixing_coefficients_mpi (block_labels, options)
        ! Module dependencies
        use solver_dimensions, only: davidson_options
        use atomic_calculation_state, only: resize_requested_levels, &
            requested_level_indices, selected_level_count
        use hamiltonian_symmetry_blocks, only: eigenvector_counts_by_block, &
            highest_selected_level_by_block, symmetry_block_count
        use transition_basis_blocks,           only: level_block_indices
        use mpi_state, only: mpi_bcast, mpi_comm_world, mpi_error_code, mpi_integer, mpi_integer4, mpi_rank
        use block_level_selection, only: read_block_level_selection
        use mpi_io_errors, only: abort_input_mpi
        implicit none (type, external)

        ! Arguments
        type(davidson_options), intent(in) :: options
        character(len=8), intent(in) :: block_labels(*)

        ! Local declarations
        integer :: storage_status
        integer :: completed_level_count, symmetry_block_index, level_index

        ! Read the selection on rank 0 and broadcast it.

        allocate(highest_selected_level_by_block(symmetry_block_count), stat=storage_status)
        if (storage_status /= 0) error stop "read_ci_mixing_coefficients_mpi: cannot allocate highest_selected_level_by_block"
        allocate(eigenvector_counts_by_block(symmetry_block_count), stat=storage_status)
        if (storage_status /= 0) error stop "read_ci_mixing_coefficients_mpi: cannot allocate eigenvector_counts_by_block"

        if (mpi_rank == 0) then
            call read_block_level_selection(block_labels,options,.false.,abort_input_mpi)
        end if

        call mpi_bcast (eigenvector_counts_by_block, symmetry_block_count, mpi_integer, 0,               &
            mpi_comm_world, mpi_error_code)
        call mpi_bcast (highest_selected_level_by_block, symmetry_block_count, mpi_integer, 0,             &
            mpi_comm_world, mpi_error_code)
        call mpi_bcast (selected_level_count, 1, mpi_integer, 0, mpi_comm_world, mpi_error_code)

        if (selected_level_count /= 0) then
            if (mpi_rank /= 0) then
                call resize_requested_levels(selected_level_count, 0)
            end if

            call mpi_bcast (requested_level_indices, selected_level_count, mpi_integer4, 0,            &
                mpi_comm_world, mpi_error_code)
        end if

        ! Map each selected level to its symmetry block.
        allocate(level_block_indices(selected_level_count), stat=storage_status)
        if (storage_status /= 0) error stop "read_ci_mixing_coefficients_mpi: cannot allocate level_block_indices"
        completed_level_count = 0
        do symmetry_block_index = 1, symmetry_block_count
            do level_index = 1, eigenvector_counts_by_block(symmetry_block_index)
                level_block_indices(level_index + completed_level_count) = symmetry_block_index
            end do
            completed_level_count = completed_level_count + eigenvector_counts_by_block(symmetry_block_index)
        end do
        if (completed_level_count /= selected_level_count) stop "read_ci_mixing_coefficients_mpi: selected level count mismatch"
        return
    end subroutine read_ci_mixing_coefficients_mpi
end module read_ci_mixing_coefficients_mpi_interface
