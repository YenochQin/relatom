module read_biorthogonal_mcp_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: read_biorthogonal_mcp
contains

    ! Read the sorted angular coefficients and apply the CI counter-transformation.
    subroutine read_biorthogonal_mcp (state_name,startup_directory,state_side,global_trace_level,mixing_file_kind, &
        output_path, occupations)
        use biorthogonal_occupations, only: occupation_table
        use biorthogonal_profile, only: profile_enabled, profile_start, profile_stop, sorted_read, transform, &
            report_transform, begin_group
        ! Module dependencies
        use biorthogonal_subshell_layout, only: biorthogonal_angular_unit
        use mixing_file_format, only: mixing_file, open_transformed_mixing_stream, write_mixing_block, close_mixing_stream
        use mpi_io_errors, only: abort_input_mpi
        use input_error_handling, only: fail_input_io
        use, intrinsic :: iso_fortran_env, only: real64, error_unit
        use eigenstate_expansions, only: hamiltonian_energy_shift, shifted_eigenvalues, csf_mixing_coefficients
        use orbital_csf_basis,           only: csf_count, orbital_count
        use selected_level_indices, only: active_level_indices, active_level_count
        use level_symmetry_metadata, only: level_parity_signs, level_two_j_plus_one
        use mcp_coefficient_storage, only: read_transfer_group, release_transfer_group, mcp_coefficient_count, &
            mcp_integral_count
        use biorthogonal_subshell_layout,         only: kappa_group_count, initial_orbital_counts_by_group, &
            final_orbital_counts_by_group, initial_orbital_positions_by_group, final_orbital_positions_by_group, &
            initial_core_counts_by_group, final_core_counts_by_group, initial_orbitals_by_group, final_orbitals_by_group, &
            max_biorthogonal_kappa_groups
        use biorthogonal_subshell_mapping,        only: active_orbitals_by_group, active_orbital_positions_by_group
        use biorthogonal_orbital_rotations,         only: initial_orbital_rotation_values, final_orbital_rotation_values
        use transition_basis_blocks, only: transition_block_count, cumulative_csf_counts
        use mpi_state, only: mpi_rank

        ! Procedure interfaces
        use transform_ci_coefficients_interface, only: transform_ci_coefficients
        use read_state_mixing_coefficients_interface, only: read_state_mixing_coefficients
        implicit none (type, external)

        ! Local declarations
        integer :: storage_status, first_row, block_rows
        type(mixing_file) :: input_file
        integer :: biorthogonal_mixing_output_unit, io_status

        ! Arguments
        type(occupation_table), intent(in) :: occupations
        character(*), intent(in) :: state_name
        character(*), intent(in) :: startup_directory
        character(*), intent(in) :: output_path
        integer, intent(in) :: state_side, global_trace_level, mixing_file_kind

        integer :: orbital_counts_by_group(max_biorthogonal_kappa_groups), inactive_counts_by_group(max_biorthogonal_kappa_groups)
        real(real64) :: ci_rotation_matrices(20*max_biorthogonal_kappa_groups*max_biorthogonal_kappa_groups)
        real(real64), pointer :: transfer_power_workspace(:), transformed_ci_workspace(:)
        integer :: symmetry_block_index, cached_csf_count, cached_orbital_count, cached_kappa_group_count, &
            rotation_group_index, ci_rotation_offset

        if (state_side == 1) then
            orbital_counts_by_group = initial_orbital_counts_by_group
            inactive_counts_by_group = initial_core_counts_by_group
            active_orbitals_by_group = initial_orbitals_by_group
            active_orbital_positions_by_group = initial_orbital_positions_by_group
            ci_rotation_matrices = initial_orbital_rotation_values
        else
            orbital_counts_by_group = final_orbital_counts_by_group
            inactive_counts_by_group = final_core_counts_by_group
            active_orbitals_by_group = final_orbitals_by_group
            active_orbital_positions_by_group = final_orbital_positions_by_group
            ci_rotation_matrices = final_orbital_rotation_values
        end if

        first_row = 1
        rewind (biorthogonal_angular_unit)
        do symmetry_block_index = 1, transition_block_count
            ! Read the CI vectors
            call read_state_mixing_coefficients(trim(startup_directory)//"/"//state_name, mixing_file_kind, &
                symmetry_block_index, input_file, block_rows)
            if (block_rows /= cumulative_csf_counts(symmetry_block_index)-first_row+1) &
                error stop "Mixing block row count differs from descriptor"
            allocate(transfer_power_workspace(block_rows*active_level_count), stat=storage_status)
            if (storage_status /= 0) error stop "read_biorthogonal_mcp: cannot allocate transfer_power_workspace"
            allocate(transformed_ci_workspace(block_rows*active_level_count), stat=storage_status)
            if (storage_status /= 0) error stop "read_biorthogonal_mcp: cannot allocate transformed_ci_workspace"
            ! Read the angular record for this symmetry block.
            read(biorthogonal_angular_unit) cached_csf_count,cached_orbital_count,cached_kappa_group_count
            if (cached_csf_count /= csf_count .or. cached_orbital_count /= orbital_count .or. &
                cached_kappa_group_count /= kappa_group_count) error stop "Invalid transfer block dimensions"
            do rotation_group_index = 1,kappa_group_count

                ! Advance the rotation offset even when this kappa has no orbitals for the current state.
                if (rotation_group_index==1) then
                    ci_rotation_offset = 1
                else
                    ci_rotation_offset = ci_rotation_offset + orbital_counts_by_group(rotation_group_index-1)** 2
                end if
                if (profile_enabled) call begin_group(symmetry_block_index, rotation_group_index)
                call read_transfer_group(biorthogonal_angular_unit)
                if (profile_enabled) then
                    call profile_stop(sorted_read)
                    call profile_start(transform)
                end if
                ! Counter-transform the CI vectors for this kappa.
                if (orbital_counts_by_group(rotation_group_index) > 0) &
                    call transform_ci_coefficients(csf_mixing_coefficients(:), block_rows, active_level_count, &
                        & rotation_group_index, &
                        orbital_counts_by_group(rotation_group_index), ci_rotation_matrices(ci_rotation_offset), &
                & inactive_counts_by_group(rotation_group_index), global_trace_level, transformed_ci_workspace, &
                    & transfer_power_workspace, occupations, symmetry_block_index)
                if (profile_enabled) then
                    call profile_stop(transform)
                    call report_transform(symmetry_block_index, rotation_group_index, mcp_integral_count, mcp_coefficient_count)
                end if
                call release_transfer_group()
            end do

            if (associated(transfer_power_workspace)) then
                deallocate(transfer_power_workspace)
            else
                write(error_unit,'(a)') "read_biorthogonal_mcp: transfer_power_workspace is not allocated"
            end if
            if (associated(transformed_ci_workspace)) then
                deallocate(transformed_ci_workspace)
            else
                write(error_unit,'(a)') "read_biorthogonal_mcp: transformed_ci_workspace is not allocated"
            end if
            ! Write the rotated CI vectors using the source symmetry directory and basis digest.
            if (mpi_rank == 0) then
                if (symmetry_block_index == 1) then
                    call open_transformed_mixing_stream(input_file, trim(output_path), &
                        biorthogonal_mixing_output_unit, io_status)
                    if (io_status /= 0) call fail_input_io(io_status, -1, &
                        "Cannot create "//trim(output_path), abort_input_mpi)
                end if
                call write_mixing_block(biorthogonal_mixing_output_unit, symmetry_block_index, active_level_indices, &
                    hamiltonian_energy_shift + shifted_eigenvalues, csf_mixing_coefficients, abort_input_mpi)
            end if

            first_row = first_row + block_rows
            deallocate(shifted_eigenvalues)
            deallocate(csf_mixing_coefficients)
            if (associated(active_level_indices)) then
                deallocate(active_level_indices)
            else
                write(error_unit,'(a)') "read_biorthogonal_mcp: active_level_indices is not allocated"
            end if
            if (associated(level_two_j_plus_one)) then
                deallocate(level_two_j_plus_one)
            else
                write(error_unit,'(a)') "read_biorthogonal_mcp: level_two_j_plus_one is not allocated"
            end if
            if (associated(level_parity_signs)) then
                deallocate(level_parity_signs)
            else
                write(error_unit,'(a)') "read_biorthogonal_mcp: level_parity_signs is not allocated"
            end if
        end do
        close (biorthogonal_angular_unit)
        close (input_file%unit)
        if (mpi_rank == 0) call close_mixing_stream(biorthogonal_mixing_output_unit, abort_input_mpi)
        return
    end subroutine read_biorthogonal_mcp
end module read_biorthogonal_mcp_interface
