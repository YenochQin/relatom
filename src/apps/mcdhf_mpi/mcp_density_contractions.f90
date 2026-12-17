! Cache group contractions for the current EOL mixing coefficients and level weights.
module mcp_density_contractions
    use iso_fortran_env, only: int64, real64
    use solver_dimensions, only: davidson_options, davidson_workspace_size
    use grasp_parameters, only: orbital_index_radix
    use mcp_file_metadata, only: max_mcp_file_multipole_rank
    use hamiltonian_symmetry_blocks, only: symmetry_block_count
    use orbital_csf_basis, only: orbital_count
    use orbital_lagrange_multipliers, only: lagrange_multiplier_count, lagrange_orbital_pair_labels
    use fixed_orbital_flags, only: is_orbital_fixed
    use debug_output_settings, only: rmcdhf_debug_flags
    use angular_reader, only: decode_mcp_label, column_map_limit
    use mpi_io_errors, only: fail_input_io_mpi
    use csf_density_matrix_element_interface, only: csf_density_matrix_element
    use angular_solver_input, only: angular_input
    use rmcdhf_mcp_io, only: mcp_epoch, mcp_cursor, mcp_buffer, read_sparse, start_channel, next_group, skip_group, read_segment, &
        profile_channel, profile_cache, mcp_now, profile_stage, ensure_buffer, read_batch_records
    implicit none (type, external)
    private

    public :: begin_density_epoch, release_contractions, prepare_contractions, contraction_bounds, &
        contracted_labels, contracted_values, record_solver_workspace, print_multiplier_potentials

    integer, allocatable :: contracted_labels(:)
    real(real64), allocatable :: contracted_values(:)
    integer(int64), allocatable :: group_bounds(:,:,:)
    integer(int64) :: solver_workspace_reserve_bytes = 0
    logical :: cache_ready = .false.
contains

    logical function print_multiplier_potentials()
        ! The direct/exchange debug listings include both members of each multiplier pair.
        print_multiplier_potentials = any(rmcdhf_debug_flags(27:30))
    end function print_multiplier_potentials

    subroutine release_contractions()
        if (allocated(contracted_labels)) deallocate(contracted_labels)
        if (allocated(contracted_values)) deallocate(contracted_values)
        if (allocated(group_bounds)) deallocate(group_bounds)
        cache_ready = .false.
    end subroutine release_contractions

    subroutine begin_density_epoch()
        call release_contractions()
        mcp_epoch = mcp_epoch + 1
    end subroutine begin_density_epoch

    subroutine record_solver_workspace(csf_count, row_count, highest_root, mixing_size, options)
        type(davidson_options), intent(in) :: options
        integer, intent(in) :: csf_count, highest_root, mixing_size
        integer(int64), intent(in) :: row_count
        integer :: limit, workspace_elements
        integer(int64) :: csf_count_wide, highest_root_wide, packed_submatrix_order, solver_workspace_bytes
        csf_count_wide = csf_count
        highest_root_wide = highest_root
        limit = options%subspace_limit(csf_count,highest_root)
        workspace_elements = davidson_workspace_size(csf_count,highest_root,limit)
        if (workspace_elements == 0) call fail_input_io_mpi(0,-1,"Invalid MCDHF solver workspace")
        packed_submatrix_order = options%initial_order(csf_count)
        ! Sparse matrix, mixing vectors, Davidson work arrays and packed LAPACK initialization.
        solver_workspace_bytes = 12*row_count + 8*(csf_count_wide+1) + 16_int64*mixing_size
        if (csf_count_wide > 1) solver_workspace_bytes = solver_workspace_bytes + &
            8_int64*workspace_elements + 24*csf_count_wide + 4*(7_int64*limit+highest_root_wide) + &
            4*packed_submatrix_order*(packed_submatrix_order+1) + 8*packed_submatrix_order*min(highest_root_wide, &
                & packed_submatrix_order) + 96*packed_submatrix_order
        solver_workspace_reserve_bytes = max(solver_workspace_reserve_bytes,solver_workspace_bytes)
    end subroutine record_solver_workspace

    subroutine contraction_bounds(symmetry_block_index, mcp_channel, first_group_index, last_group_index)
        integer, intent(in) :: symmetry_block_index, mcp_channel
        integer(int64), intent(out) :: first_group_index, last_group_index
        first_group_index = group_bounds(1,mcp_channel,symmetry_block_index)
        last_group_index = group_bounds(2,mcp_channel,symmetry_block_index)
    end subroutine contraction_bounds

    real(real64) function contract_group(cursor, buffer, sparse_column_ends, sparse_row_indices, &
        & extended_optimal_level) result(contracted_group_value)
        type(mcp_cursor), intent(inout) :: cursor
        type(mcp_buffer), intent(inout) :: buffer
        integer, intent(in) :: sparse_column_ends(0:), sparse_row_indices(:)
        logical, intent(in) :: extended_optimal_level
        integer :: segment_contribution_count, contribution_index, csf_row_index, csf_column_index, symmetry_block_index
        integer(int64) :: first_contribution_index
        real(real64) :: weighted_coefficient_contribution, timing_start
        symmetry_block_index = cursor%block
        contracted_group_value = 0.0_real64
        do first_contribution_index = 1, cursor%group%count, read_batch_records
            segment_contribution_count = int(min(int(read_batch_records,int64),cursor%group%count-first_contribution_index+1))
            call read_segment(cursor,buffer,first_contribution_index,segment_contribution_count,sparse_column_ends)
            timing_start = mcp_now()
            do contribution_index = 1, segment_contribution_count
                csf_row_index = sparse_row_indices(buffer%positions(contribution_index))
                csf_column_index = buffer%columns(contribution_index)
                if (csf_row_index < 1 .or. csf_row_index > csf_column_index) &
                    call fail_input_io_mpi(0,cursor%unit,"spin-angular contraction sparse row outside column")
                weighted_coefficient_contribution = csf_density_matrix_element(extended_optimal_level,csf_row_index, &
                    & csf_column_index,symmetry_block_index)*buffer%values(contribution_index)
                if (csf_row_index /= csf_column_index) weighted_coefficient_contribution = &
                    & weighted_coefficient_contribution + weighted_coefficient_contribution
                contracted_group_value = contracted_group_value + weighted_coefficient_contribution
            end do
            cursor%accumulate_seconds = cursor%accumulate_seconds + (mcp_now() - timing_start)
        end do
    end function contract_group

    subroutine prepare_contractions(extended_optimal_level)
        logical, intent(in) :: extended_optimal_level
        integer :: mcp_channel, symmetry_block_index, allocation_status, multiplier_index, packed_label, &
            & decoded_integral_orbital_indices(4), sparse_row_count, sparse_column_count, buffer_capacity
        integer(int64) :: structure_bytes, table_bytes, peak_workspace_bytes, stored_group_count, &
            & peak_sparse_structure_bytes_used, sparse_row_capacity, sparse_column_capacity
        integer, allocatable :: sparse_rows(:), column_ends(:)
        logical :: requires_potential(orbital_count), sparse_loaded
        real(real64) :: contraction_scan_start_time
        type(mcp_cursor) :: cursor
        type(mcp_buffer) :: buffer

        if (cache_ready) return
        contraction_scan_start_time = mcp_now()
        sparse_row_capacity = maxval(angular_input%file%blocks%sparse_positions)
        sparse_column_capacity = maxval(angular_input%file%blocks%local_columns)
        buffer_capacity = int(min(int(read_batch_records,int64),maxval(angular_input%file%blocks%contribution_count)))
        allocate(sparse_rows(sparse_row_capacity),column_ends(0:sparse_column_capacity), &
            & contracted_labels(sum(angular_input%file%blocks%group_count)), &
            contracted_values(sum(angular_input%file%blocks%group_count)), &
            group_bounds(2,31:32+max_mcp_file_multipole_rank,symmetry_block_count), &
            stat=allocation_status)
        if (allocation_status == 0) call ensure_buffer(buffer,buffer_capacity,allocation_status)
        if (allocation_status /= 0) call fail_input_io_mpi(allocation_status,angular_input%file%unit, &
            & "spin-angular allocate density contraction workspace")
        column_ends(0) = 0
        structure_bytes = 4*(sparse_row_capacity+sparse_column_capacity+1)
        table_bytes = 12*sum(angular_input%file%blocks%group_count) + &
            16_int64*(max_mcp_file_multipole_rank+2)*symmetry_block_count
        peak_workspace_bytes = max(solver_workspace_reserve_bytes,structure_bytes + table_bytes + &
            & 16_int64*buffer_capacity + &
            maxval(angular_input%file%blocks%data_offset-angular_input%file%blocks%sparse_offset) + &
            12_int64*angular_input%file%header%segment_capacity + 4*min(sparse_row_capacity,column_map_limit))

        ! Each multiplier formula uses only the varied sides. Frozen orbitals may still
        ! occur in a group with a varied orbital and contribute to its potential.
        requires_potential = .not. is_orbital_fixed(:orbital_count)
        if (print_multiplier_potentials()) then
            do multiplier_index = 1, lagrange_multiplier_count
                packed_label = lagrange_orbital_pair_labels(multiplier_index)
                requires_potential(mod(packed_label,orbital_index_radix)) = .true.
                requires_potential(packed_label/orbital_index_radix) = .true.
            end do
        end if

        stored_group_count = 0
        peak_sparse_structure_bytes_used = 0
        do symmetry_block_index = 1, symmetry_block_count
            sparse_row_count = int(angular_input%file%blocks(symmetry_block_index)%sparse_positions)
            sparse_column_count = int(angular_input%file%blocks(symmetry_block_index)%local_columns)
            sparse_loaded = .false.
            do mcp_channel = 31, 32+max_mcp_file_multipole_rank
                group_bounds(1,mcp_channel,symmetry_block_index) = stored_group_count+1
                call start_channel(cursor,symmetry_block_index,mcp_channel)
                do while (next_group(cursor))
                    packed_label = int(cursor%group%label)
                    call decode_mcp_label(packed_label,mcp_channel==31,decoded_integral_orbital_indices)
                    if (.not. any(requires_potential(decoded_integral_orbital_indices))) then
                        call skip_group(cursor)
                        cycle
                    end if
                    if (.not. sparse_loaded) then
                        call read_sparse(symmetry_block_index,column_ends(1:sparse_column_count), &
                            & sparse_rows(:sparse_row_count),"contraction")
                        peak_sparse_structure_bytes_used = max(peak_sparse_structure_bytes_used, &
                            & 4_int64*(int(sparse_row_count,int64)+sparse_column_count+1))
                        sparse_loaded = .true.
                    end if
                    stored_group_count = stored_group_count+1
                    contracted_labels(stored_group_count) = packed_label
                    ! The sum for an unselected block is still evaluated. This preserves signed zeros and IEEE behavior.
                    contracted_values(stored_group_count) = contract_group(cursor,buffer, &
                        & column_ends(:sparse_column_count),sparse_rows(:sparse_row_count),extended_optimal_level)
                end do
                group_bounds(2,mcp_channel,symmetry_block_index) = stored_group_count
                call profile_channel("contraction",0,cursor)
            end do
        end do
        call profile_cache(structure_bytes,table_bytes,solver_workspace_reserve_bytes,peak_workspace_bytes,"allocated peak bounds")
        call profile_cache(peak_sparse_structure_bytes_used,12*stored_group_count+ &
            & 16_int64*(max_mcp_file_multipole_rank+2)*symmetry_block_count, &
            solver_workspace_reserve_bytes,peak_workspace_bytes,"used")
        call profile_stage("contraction_scan",0,0,contraction_scan_start_time)
        cache_ready = .true.
    end subroutine prepare_contractions
end module mcp_density_contractions
