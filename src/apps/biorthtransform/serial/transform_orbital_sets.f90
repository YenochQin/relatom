! Apply the biorthogonal transformations to the initial and final radial orbital sets.
module transform_orbital_sets_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: transform_orbital_sets
contains

    ! The orbital counts include inactive and active orbitals in each kappa group.
    ! Rotate the large and small radial components in place and return the corresponding CI counter-rotations.
    subroutine transform_orbital_sets(initial_orbitals, initial_orbital_counts_by_group, &
                & unused_initial_inactive_counts, final_orbitals, final_orbital_counts_by_group, &
                & unused_final_inactive_counts, &
        radial_point_count, kappa_group_count, workspace, workspace_size, global_trace_level, initial_orbital_rotations, &
                & initial_ci_rotations, final_orbital_rotations, final_ci_rotations)
        ! Module dependencies
        use radial_wavefunctions, only: radial_orbital_set
        use biorthogonal_subshell_layout, only: set_unpaired_rotations, rotate_orbital_metadata
        use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
        use, intrinsic :: iso_fortran_env, only: real64

        ! Procedure interfaces
        use find_integer_extremum_interface, only: find_integer_extremum
        use calculate_subshell_overlap_interface, only: calculate_subshell_overlap
        use invert_dense_submatrix_interface, only: invert_dense_submatrix
        use multiply_submatrices_interface, only: multiply_submatrices
        use build_subshell_transformation_matrix_interface, only: build_subshell_transformation_matrix
        use combine_upper_lower_factors_interface, only: combine_upper_lower_factors
        use write_matrix_interface, only: write_matrix
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: radial_point_count,  kappa_group_count
        integer, intent(in) :: workspace_size,  global_trace_level
        integer, intent(in) :: initial_orbital_counts_by_group(kappa_group_count), final_orbital_counts_by_group(kappa_group_count)
        integer :: unused_initial_inactive_counts(kappa_group_count), unused_final_inactive_counts(kappa_group_count)
        type(radial_orbital_set), intent(inout) :: initial_orbitals, final_orbitals
        real(real64)  :: initial_orbital_rotations(*), final_orbital_rotations(*)
        real(real64) :: initial_ci_rotations(*), final_ci_rotations(*)
        real(real64), target, intent(inout) :: workspace(*)

        ! Local declarations
        integer :: local_trace_level, trace_level, first_initial_orbital, first_final_orbital, max_initial_group_size, &
                & max_final_group_size, max_kappa_group_size, total_initial_orbitals, &
            total_final_orbitals, next_workspace_index, initial_components_start, final_components_start, &
                & rotated_components_start, full_overlap_start, overlap_block_start, inverse_overlap_start, &
            initial_rotation_start, final_rotation_start, auxiliary_workspace_start, kappa_group_index, initial_rotation_offset, &
                & final_rotation_offset, initial_orbital_count, final_orbital_count, paired_orbital_count, &
                    & initial_orbital_position,&
            final_orbital_position, larger_components_start, smaller_components_start, larger_orbital_count, &
                & smaller_orbital_count, &
                & larger_rotation_start, smaller_rotation_start, unpaired_orbital_count, rotation_column_index, &
            initial_ci_rotation_start, orbital_index, final_ci_rotation_start
        integer :: last_initial_orbital, last_final_orbital
        integer :: paired_matrix_size, correction_size, source_column_start, destination_column_start
        real(real64), pointer, contiguous :: initial_component_block(:,:), final_component_block(:,:), rotated_component_block(:,:)
        real(real64), pointer, contiguous :: paired_rotation(:,:), inverse_overlap(:,:), transposed_block(:,:)
        real(real64) :: diagonal_element, inverse_diagonal_element

        local_trace_level = 0
        trace_level = max(local_trace_level,global_trace_level)
        if (trace_level >= 1) then
            write (output_unit, *)
            write (output_unit, *) "                   *************************"
            write (output_unit, *) "Starting the biorthogonal orbital transformation"
            write (output_unit, *) "                   *************************"
            write (output_unit, *)
        end if
        first_initial_orbital = 1
        first_final_orbital = 1
        max_initial_group_size = find_integer_extremum(initial_orbital_counts_by_group,kappa_group_count,1)
        max_final_group_size = find_integer_extremum(final_orbital_counts_by_group,kappa_group_count,1)
        max_kappa_group_size = max(max_initial_group_size,max_final_group_size)
        if (trace_level >= 10) write (output_unit, "(a,t24,a,i0)") &
            "max_initial_group_size", "= ", max_initial_group_size, "max_final_group_size", "= ", max_final_group_size, &
            "max_kappa_group_size", "= ", max_kappa_group_size
        total_initial_orbitals = sum(initial_orbital_counts_by_group)
        total_final_orbitals = sum(final_orbital_counts_by_group)
        if (trace_level >= 10) write (output_unit, "(a,t24,a,i0)") &
            "total_initial_orbitals", "= ", total_initial_orbitals, "total_final_orbitals", "= ", total_final_orbitals
        ! Scratch space for orbital rotations
        next_workspace_index = 1
        initial_components_start = next_workspace_index
        next_workspace_index = next_workspace_index + max_initial_group_size*radial_point_count
        write (output_unit, "(2x,a,t30,a,i0)") "initial_components_start", "= ", initial_components_start
        write (output_unit, "(2x,a,t30,a,i0)") "next_workspace_index", "= ", next_workspace_index
        final_components_start = next_workspace_index
        next_workspace_index = next_workspace_index + max_final_group_size*radial_point_count
        write (output_unit, "(2x,a,t30,a,i0)") "final_components_start", "= ", final_components_start
        write (output_unit, "(2x,a,t30,a,i0)") "next_workspace_index", "= ", next_workspace_index
        rotated_components_start = next_workspace_index
        next_workspace_index = next_workspace_index + max_kappa_group_size*radial_point_count
        write (output_unit, "(2x,a,t30,a,i0)") "rotated_components_start", "= ", rotated_components_start
        write (output_unit, "(2x,a,t30,a,i0)") "next_workspace_index", "= ", next_workspace_index
        ! Reserve workspace for the full overlap matrix and its per-kappa blocks.
        full_overlap_start = next_workspace_index
        next_workspace_index = next_workspace_index + total_initial_orbitals*total_final_orbitals
        write (output_unit, "(2x,a,t30,a,i0)") "full_overlap_start", "= ", full_overlap_start
        write (output_unit, "(2x,a,t30,a,i0)") "next_workspace_index", "= ", next_workspace_index
        overlap_block_start = next_workspace_index
        next_workspace_index = next_workspace_index + max_kappa_group_size**2
        write (output_unit, "(2x,a,t30,a,i0)") "overlap_block_start", "= ", overlap_block_start
        write (output_unit, "(2x,a,t30,a,i0)") "next_workspace_index", "= ", next_workspace_index
        inverse_overlap_start = next_workspace_index
        next_workspace_index = next_workspace_index + max_kappa_group_size**2
        write (output_unit, "(2x,a,t30,a,i0)") "inverse_overlap_start", "= ", inverse_overlap_start
        write (output_unit, "(2x,a,t30,a,i0)") "next_workspace_index", "= ", next_workspace_index
        initial_rotation_start = next_workspace_index
        next_workspace_index = next_workspace_index + max_kappa_group_size**2
        write (output_unit, "(2x,a,t30,a,i0)") "initial_rotation_start", "= ", initial_rotation_start
        write (output_unit, "(2x,a,t30,a,i0)") "next_workspace_index", "= ", next_workspace_index
        final_rotation_start = next_workspace_index
        next_workspace_index = next_workspace_index + max_kappa_group_size**2
        write (output_unit, "(2x,a,t30,a,i0)") "final_rotation_start", "= ", final_rotation_start
        write (output_unit, "(2x,a,t30,a,i0)") "next_workspace_index", "= ", next_workspace_index
        auxiliary_workspace_start = next_workspace_index
        next_workspace_index = next_workspace_index + max_kappa_group_size**2 + max_kappa_group_size*(max_kappa_group_size + 1)
        write (output_unit, "(2x,a,t30,a,i0)") "auxiliary_workspace_start", "= ", auxiliary_workspace_start
        write (output_unit, "(2x,a,t30,a,i0)") "next_workspace_index", "= ", next_workspace_index
        if (workspace_size <= next_workspace_index - 1) then
            write (error_unit,*)"Insufficient workspace for the orbital transformation."
            write (error_unit,*)" Increase workspace_size before calling transform_orbital_sets."
            write (error_unit,*)" Available and required workspace sizes (elements): ", workspace_size, &
                next_workspace_index - 1
            stop "Insufficient workspace_size in transform_orbital_sets"
        end if
        ! View each radial workspace as columns of complete orbitals.
        initial_component_block(1:radial_point_count,1:max_initial_group_size) => &
            workspace(initial_components_start:final_components_start-1)
        final_component_block(1:radial_point_count,1:max_final_group_size) => &
            workspace(final_components_start:rotated_components_start-1)
        rotated_component_block(1:radial_point_count,1:max_kappa_group_size) => &
            workspace(rotated_components_start:full_overlap_start-1)
        call calculate_subshell_overlap (workspace(full_overlap_start), total_initial_orbitals,total_final_orbitals)

        do kappa_group_index = 1, kappa_group_count
            if (trace_level >= 5) then
                write (output_unit, "(2x,a,t30,a,i0)") "kappa_group_index", "= ", kappa_group_index
                write (output_unit, *) "       Orbital rotation..."
            end if
            ! Locate this kappa group's block in the packed rotation matrices.
            if (kappa_group_index == 1) then
                initial_rotation_offset = 1
                final_rotation_offset = 1
            else
                initial_rotation_offset = initial_rotation_offset + initial_orbital_counts_by_group(kappa_group_index-1)**2
                final_rotation_offset = final_rotation_offset + final_orbital_counts_by_group(kappa_group_index-1)**2
            end if
            if (trace_level >= 1) then
                write (output_unit, *)
                write (output_unit, "(a,i0)") &
                    "Subshell transformations for kappa_group_index = ", kappa_group_index
                write (output_unit, *)
            end if
            initial_orbital_count = initial_orbital_counts_by_group(kappa_group_index)
            final_orbital_count = final_orbital_counts_by_group(kappa_group_index)
            ! Locate the first orbital of this kappa in each state's orbital list.
            if (kappa_group_index == 1) then
                first_initial_orbital = 1
                first_final_orbital = 1
            else
                first_initial_orbital = first_initial_orbital + initial_orbital_counts_by_group(kappa_group_index-1)
                first_final_orbital = first_final_orbital + final_orbital_counts_by_group(kappa_group_index-1)
            end if

            paired_orbital_count = min(initial_orbital_count,final_orbital_count)

            if (paired_orbital_count == 0) then
                ! No cross-state constraint acts on a kappa present on only one side.
                if (initial_orbital_count > 0) then
                    call set_unpaired_rotations(initial_orbital_count, initial_orbital_rotations(initial_rotation_offset), &
                        initial_ci_rotations(initial_rotation_offset))
                else if (final_orbital_count > 0) then
                    call set_unpaired_rotations(final_orbital_count, final_orbital_rotations(final_rotation_offset), &
                        final_ci_rotations(final_rotation_offset))
                end if
                cycle
            end if

            do initial_orbital_position = 1, paired_orbital_count
                do final_orbital_position = 1, paired_orbital_count
                    workspace(overlap_block_start+(final_orbital_position-1)*paired_orbital_count+initial_orbital_position- &
                & 1) = workspace(full_overlap_start-1+(final_orbital_position+first_final_orbital-1-1)*total_initial_orbitals&
                        +initial_orbital_position+first_initial_orbital-1)
                end do
            end do
            if (trace_level >= 15) then
                write (output_unit, *) " Overlap matrix "
                call write_matrix (workspace(overlap_block_start), paired_orbital_count, paired_orbital_count, &
                & paired_orbital_count, paired_orbital_count)
            end if
            paired_matrix_size = paired_orbital_count**2
            paired_rotation(1:paired_orbital_count,1:paired_orbital_count) => &
                workspace(initial_rotation_start:initial_rotation_start+paired_matrix_size-1)
            inverse_overlap(1:paired_orbital_count,1:paired_orbital_count) => &
                workspace(inverse_overlap_start:inverse_overlap_start+paired_matrix_size-1)
            transposed_block(1:paired_orbital_count,1:paired_orbital_count) => &
                workspace(auxiliary_workspace_start:auxiliary_workspace_start+paired_matrix_size-1)
            ! Invert the square overlap block S for the paired orbitals.
            workspace(inverse_overlap_start:inverse_overlap_start+paired_matrix_size-1) = &
                workspace(overlap_block_start:overlap_block_start+paired_matrix_size-1)
            call invert_dense_submatrix (workspace(inverse_overlap_start), workspace(initial_rotation_start), &
                & paired_orbital_count, paired_orbital_count)

            ! Use the UL factorization of S^(-1) to obtain upper triangular rotations with C_i^T S C_f = I.
            workspace(overlap_block_start:overlap_block_start+paired_matrix_size-1) = &
                workspace(inverse_overlap_start:inverse_overlap_start+paired_matrix_size-1)
            call combine_upper_lower_factors (workspace(overlap_block_start), workspace(final_rotation_start), &
                & workspace(initial_rotation_start), paired_orbital_count, workspace(auxiliary_workspace_start))
            transposed_block = transpose(paired_rotation)
            paired_rotation = transposed_block
            ! Extend the rotation when one state has extra orbitals of this kappa.
            if (initial_orbital_count/=final_orbital_count .and. initial_orbital_count/=0 .and. final_orbital_count/=0) then
                if (initial_orbital_count > final_orbital_count) then
                    larger_components_start = initial_components_start
                    smaller_components_start = final_components_start
                    larger_orbital_count = initial_orbital_count
                    smaller_orbital_count = final_orbital_count
                    larger_rotation_start = initial_rotation_start
                    smaller_rotation_start = final_rotation_start
                else
                    larger_components_start = final_components_start
                    smaller_components_start = initial_components_start
                    larger_orbital_count = final_orbital_count
                    smaller_orbital_count = initial_orbital_count
                    larger_rotation_start = final_rotation_start
                    smaller_rotation_start = initial_rotation_start
                end if
                unpaired_orbital_count = larger_orbital_count - smaller_orbital_count
                ! Cancel the overlap X with the extra orbitals using Y = -S^(-1) X.
                ! Use S^T instead of S when the extra orbitals belong to the initial state.
                if (initial_orbital_count > final_orbital_count) then
                    ! Rows are final orbitals and columns are initial orbitals.
                    do initial_orbital_position = smaller_orbital_count + 1, larger_orbital_count
                        do final_orbital_position = 1, final_orbital_count
                            workspace(overlap_block_start+(initial_orbital_position-smaller_orbital_count-1)*final_orbital_count+ &
                & final_orbital_position-1) = workspace(full_overlap_start-1+(final_orbital_position+first_final_orbital-1-&
                                1)*total_initial_orbitals+initial_orbital_position+first_initial_orbital-1)
                        end do
                    end do
                else if (final_orbital_count > initial_orbital_count) then
                    ! Rows are initial orbitals and columns are final orbitals.
                    do final_orbital_position = smaller_orbital_count + 1, larger_orbital_count
                        do initial_orbital_position = 1, initial_orbital_count
                            workspace(overlap_block_start+(final_orbital_position-smaller_orbital_count-1)*initial_orbital_count+ &
                & initial_orbital_position-1) = workspace(full_overlap_start-1+(final_orbital_position+first_final_orbital-1-&
                                1)*total_initial_orbitals+initial_orbital_position+first_initial_orbital-1)
                        end do
                    end do
                end if
                if (initial_orbital_count > final_orbital_count) then
                    transposed_block = transpose(inverse_overlap)
                    inverse_overlap = transposed_block
                end if
                call multiply_submatrices (workspace(auxiliary_workspace_start), workspace(inverse_overlap_start), &
                & workspace(overlap_block_start), smaller_orbital_count, unpaired_orbital_count, smaller_orbital_count, &
                    smaller_orbital_count, smaller_orbital_count, unpaired_orbital_count, 0)
                correction_size = smaller_orbital_count*unpaired_orbital_count
                workspace(overlap_block_start:overlap_block_start+correction_size-1) = &
                    workspace(auxiliary_workspace_start:auxiliary_workspace_start+correction_size-1)*(-1.0_real64)
                ! Assemble the rotation for the larger orbital set, column by column.
                workspace(auxiliary_workspace_start:auxiliary_workspace_start+larger_orbital_count**2-1) = 0.0_real64
                do rotation_column_index = 1, larger_orbital_count
                    destination_column_start = auxiliary_workspace_start + (rotation_column_index-1)*larger_orbital_count
                    if (rotation_column_index <= paired_orbital_count) then
                        source_column_start = larger_rotation_start + (rotation_column_index-1)*paired_orbital_count
                    else
                        source_column_start = overlap_block_start + &
                            (rotation_column_index-smaller_orbital_count-1)*smaller_orbital_count
                        workspace(destination_column_start+rotation_column_index-1) = 1.0_real64
                    end if
                    workspace(destination_column_start:destination_column_start+smaller_orbital_count-1) = &
                        workspace(source_column_start:source_column_start+smaller_orbital_count-1)
                end do
                workspace(larger_rotation_start:larger_rotation_start+larger_orbital_count**2-1) = &
                    workspace(auxiliary_workspace_start:auxiliary_workspace_start+larger_orbital_count**2-1)
            end if
            ! Store both orbital rotations.
            initial_orbital_rotations(initial_rotation_offset:initial_rotation_offset+initial_orbital_count**2-1) = &
                workspace(initial_rotation_start:initial_rotation_start+initial_orbital_count**2-1)
            final_orbital_rotations(final_rotation_offset:final_rotation_offset+final_orbital_count**2-1) = &
                workspace(final_rotation_start:final_rotation_start+final_orbital_count**2-1)
            ! Rotate the large radial components.
            last_initial_orbital = first_initial_orbital + initial_orbital_count - 1
            last_final_orbital = first_final_orbital + final_orbital_count - 1
            call rotate_orbital_metadata(initial_orbitals%origin_parameters(first_initial_orbital:last_initial_orbital), &
                initial_orbitals%last_grid_index(first_initial_orbital:last_initial_orbital), workspace(initial_rotation_start))
            call rotate_orbital_metadata(final_orbitals%origin_parameters(first_final_orbital:last_final_orbital), &
                final_orbitals%last_grid_index(first_final_orbital:last_final_orbital), workspace(final_rotation_start))
            initial_component_block(:,:initial_orbital_count) = &
                initial_orbitals%large_components(:radial_point_count,first_initial_orbital:last_initial_orbital)
            final_component_block(:,:final_orbital_count) = &
                final_orbitals%large_components(:radial_point_count,first_final_orbital:last_final_orbital)
            write (output_unit, *) "Transformation matrices initial"
            call write_matrix (workspace(initial_rotation_start), initial_orbital_count, initial_orbital_count, &
                & initial_orbital_count, initial_orbital_count)
            call multiply_submatrices (workspace(rotated_components_start), workspace(initial_components_start), &
                & workspace(initial_rotation_start), radial_point_count, initial_orbital_count, radial_point_count, &
                & initial_orbital_count, &
                initial_orbital_count, initial_orbital_count, 0)
            initial_orbitals%large_components(:radial_point_count,first_initial_orbital:last_initial_orbital) = &
                rotated_component_block(:,:initial_orbital_count)
            write (output_unit, *) "Transformation matrices final"
            call write_matrix (workspace(final_rotation_start), final_orbital_count, final_orbital_count, final_orbital_count, &
                & final_orbital_count)
            call multiply_submatrices (workspace(rotated_components_start), workspace(final_components_start), &
                & workspace(final_rotation_start), radial_point_count, final_orbital_count, radial_point_count, &
                & final_orbital_count, &
                final_orbital_count, final_orbital_count, 0)
            final_orbitals%large_components(:radial_point_count,first_final_orbital:last_final_orbital) = &
                rotated_component_block(:,:final_orbital_count)
            ! Rotate the small radial components.
            initial_component_block(:,:initial_orbital_count) = &
                initial_orbitals%small_components(:radial_point_count,first_initial_orbital:last_initial_orbital)
            final_component_block(:,:final_orbital_count) = &
                final_orbitals%small_components(:radial_point_count,first_final_orbital:last_final_orbital)
            call multiply_submatrices (workspace(rotated_components_start), workspace(initial_components_start), &
                & workspace(initial_rotation_start), radial_point_count, initial_orbital_count, radial_point_count, &
                & initial_orbital_count, &
                initial_orbital_count, initial_orbital_count, 0)
            initial_orbitals%small_components(:radial_point_count,first_initial_orbital:last_initial_orbital) = &
                rotated_component_block(:,:initial_orbital_count)
            call multiply_submatrices (workspace(rotated_components_start), workspace(final_components_start), &
                & workspace(final_rotation_start), radial_point_count, final_orbital_count, radial_point_count, &
                & final_orbital_count, &
                final_orbital_count, final_orbital_count, 0)
            final_orbitals%small_components(:radial_point_count,first_final_orbital:last_final_orbital) = &
                rotated_component_block(:,:final_orbital_count)
            if (trace_level >= 1) then
                write (output_unit, *) " Test of overlap of biorthonormal functions"
                ! Rows are initial orbitals and columns are final orbitals.
                do final_orbital_position = 1, final_orbital_count
                    do initial_orbital_position = 1, initial_orbital_count
                        workspace(overlap_block_start+(final_orbital_position-1)*initial_orbital_count+initial_orbital_position- &
                & 1) = workspace(full_overlap_start-1+(final_orbital_position+first_final_orbital-1-1)*total_initial_orbitals&
                            +initial_orbital_position+first_initial_orbital-1)
                    end do
                end do
                call multiply_submatrices (workspace(auxiliary_workspace_start), workspace(initial_rotation_start), &
                & workspace(overlap_block_start), initial_orbital_count, final_orbital_count, initial_orbital_count, &
                & initial_orbital_count, initial_orbital_count&
                    , final_orbital_count, 1)
                call multiply_submatrices (workspace(overlap_block_start), workspace(auxiliary_workspace_start), &
                & workspace(final_rotation_start), initial_orbital_count, final_orbital_count, initial_orbital_count, &
                & final_orbital_count, final_orbital_count&
                    , final_orbital_count, 0)
                write (output_unit, *) &
                    " new overlap matrix ( should be 1 on the diagonal, 0 elsewhere )"
                call write_matrix (workspace(overlap_block_start), initial_orbital_count, final_orbital_count, &
                & initial_orbital_count, final_orbital_count)
            end if

            if (trace_level >= 1) then
                write (output_unit, *)
                write (output_unit, *) " Orbital rotation matrix for the initial state"
                call write_matrix (initial_orbital_rotations(initial_rotation_offset), initial_orbital_count, &
                & initial_orbital_count, initial_orbital_count, initial_orbital_count)
                write (output_unit, *) " Orbital rotation matrix for the final state"
                call write_matrix (final_orbital_rotations(final_rotation_offset), final_orbital_count, final_orbital_count, &
                & final_orbital_count, final_orbital_count)
                write (output_unit, *)
            end if
            ! Build the initial-state CI counter-rotation.
            initial_ci_rotation_start = overlap_block_start
            call build_subshell_transformation_matrix (workspace(initial_rotation_start), workspace(initial_ci_rotation_start), &
                & workspace(auxiliary_workspace_start), initial_orbital_count)
            do orbital_index = 1, initial_orbital_count
                source_column_start = initial_ci_rotation_start + (orbital_index-1)*initial_orbital_count
                diagonal_element = workspace(source_column_start+orbital_index-1)
                inverse_diagonal_element = 1.0_real64/diagonal_element
                associate (prefix => workspace(source_column_start:source_column_start+orbital_index-2))
                    prefix = prefix*inverse_diagonal_element
                end associate
            end do
            initial_ci_rotations(initial_rotation_offset:initial_rotation_offset+initial_orbital_count**2-1) = &
                workspace(initial_ci_rotation_start:initial_ci_rotation_start+initial_orbital_count**2-1)
            ! Build the final-state CI counter-rotation.
            final_ci_rotation_start = overlap_block_start
            call build_subshell_transformation_matrix (workspace(final_rotation_start), workspace(final_ci_rotation_start), &
                & workspace(auxiliary_workspace_start), final_orbital_count)
            do orbital_index = 1, final_orbital_count
                source_column_start = final_ci_rotation_start + (orbital_index-1)*final_orbital_count
                diagonal_element = workspace(source_column_start+orbital_index-1)
                inverse_diagonal_element = 1.0_real64/diagonal_element
                associate (prefix => workspace(source_column_start:source_column_start+orbital_index-2))
                    prefix = prefix*inverse_diagonal_element
                end associate
            end do
            final_ci_rotations(final_rotation_offset:final_rotation_offset+final_orbital_count**2-1) = &
                workspace(final_ci_rotation_start:final_ci_rotation_start+final_orbital_count**2-1)
            if (trace_level < 1) cycle
            write (output_unit, *)
            write (output_unit, *) " Configuration interaction rotation matrix for the initial state"
            call write_matrix (initial_ci_rotations(initial_rotation_offset), initial_orbital_count, initial_orbital_count, &
                & initial_orbital_count, initial_orbital_count)
            write (output_unit, *) " Configuration interaction rotation matrix for the final state"
            call write_matrix (final_ci_rotations(final_rotation_offset), final_orbital_count, final_orbital_count, &
                & final_orbital_count, final_orbital_count)
            write (output_unit, *)

        end do
        return
    end subroutine transform_orbital_sets
end module transform_orbital_sets_interface
