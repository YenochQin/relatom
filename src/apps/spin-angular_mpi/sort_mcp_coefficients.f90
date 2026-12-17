module sort_mcp_coefficients_interface
    use input_error_handling, only: fail_file_io
    implicit none (type, external)

    ! Module interface
    private
    public :: sort_mcp_coefficients
contains

    ! Sort a rank's scratch contributions by packed radial-integral label.
    ! Store each equal-label group in the indexed shard.
    subroutine sort_mcp_coefficients(mcp_channel_index, coefficient_count, distinct_integral_count, print_details, &
        & symmetry_block_index, &
        indexed_output, reuse)
        ! Module dependencies
        use native_lbl_reuse, only: reuse_source, group_cursor, next_group
        use mpi_indexed_mcp, only: indexed_mcp, start_indexed_channel, write_indexed_group
        use mcp_generation_options, only: mcp_temporary_units
        use debug_output_settings, only: angular_debug_unit, ensure_debug_output
        use, intrinsic :: iso_fortran_env, only: int64, real64, error_unit
        use grasp_parameters,   only: orbital_index_radix
        use orbital_csf_basis,           only: orbital_principal_n, orbital_symmetry_labels
        use rangular_profile, only: stage_clock, record_stage
        implicit none (type, external)

        ! Local declarations
        integer :: record_status
        character(512) :: record_message
        integer :: storage_status
        integer :: heap_parent_index, heap_child_index

        ! Arguments
        integer, intent(in) :: mcp_channel_index
        integer, intent(in) :: coefficient_count
        integer, intent(out)  :: distinct_integral_count
        integer, intent(in)   :: symmetry_block_index
        logical, intent(in)   :: print_details
        type(indexed_mcp), intent(inout) :: indexed_output
        type(reuse_source), intent(in) :: reuse
        type(group_cursor) :: cursor

        ! Local constants

        ! Local declarations
        integer, pointer :: csf_column_indices(:), matrix_element_positions(:), packed_orbital_labels(:)
        real(real64), allocatable :: angular_coefficients(:)
        integer :: stored_symmetry_block_index, coefficient_index, &
            & heap_root_index, heap_end_index, &
            & saved_csf_column, &
            & saved_matrix_position, saved_orbital_label, &
            & group_coefficient_index,&
            group_orbital_label, first_group_index, last_group_index, group_contribution_count, orbital_a, orbital_b, &
                & multipole_rank, orbital_d, orbital_c
        real(real64) :: saved_coefficient
        character :: mcp_record_signature*3
        integer(int64) :: read_start_count, sort_start_count, write_start_count

        call start_indexed_channel(indexed_output,mcp_channel_index-30)
        read_start_count = stage_clock()
        read(mcp_temporary_units(mcp_channel_index), iostat=record_status, iomsg=record_message) mcp_record_signature, &
            stored_symmetry_block_index
        if (record_status /= 0) &
            call fail_file_io("Reading temporary MCP channel", record_status, record_message, symmetry_block_index)
        if (symmetry_block_index /= stored_symmetry_block_index) then
            write (error_unit, *) "sort_mcp_coefficients: symmetry_block_index = ", symmetry_block_index, &
                " differs from stored_symmetry_block_index = ", stored_symmetry_block_index
            call fail_file_io("Temporary MCP channel", 0, "Block mismatch", symmetry_block_index)
        end if
        if (coefficient_count > 0) then
            allocate(angular_coefficients(coefficient_count), stat=storage_status)
            if (storage_status /= 0) error stop "sort_mcp_coefficients: cannot allocate angular_coefficients"
            allocate(csf_column_indices(coefficient_count), stat=storage_status)
            if (storage_status /= 0) error stop "sort_mcp_coefficients: cannot allocate csf_column_indices"
            allocate(matrix_element_positions(coefficient_count), stat=storage_status)
            if (storage_status /= 0) error stop "sort_mcp_coefficients: cannot allocate matrix_element_positions"
            allocate(packed_orbital_labels(coefficient_count), stat=storage_status)
            if (storage_status /= 0) error stop "sort_mcp_coefficients: cannot allocate packed_orbital_labels"
            ! Scratch records store (column, sparse position, packed label, coefficient).
            do coefficient_index = 1, coefficient_count
                read(mcp_temporary_units(mcp_channel_index), iostat=record_status, &
                    iomsg=record_message) csf_column_indices(coefficient_index), &
                    & matrix_element_positions(coefficient_index), &
                    & packed_orbital_labels(coefficient_index), angular_coefficients(coefficient_index)
                if (record_status /= 0) &
                    call fail_file_io("Reading temporary MCP channel", record_status, record_message, symmetry_block_index)
            end do
        end if
        call record_stage("sort_scratch_readback", symmetry_block_index, read_start_count, &
            int(coefficient_count,int64), mcp_channel_index, "disk")
        sort_start_count = stage_clock()
        ! Heapsort after Press et al. Move the column, position and coefficient with each label.
        if (coefficient_count > 1) then
            heap_root_index = coefficient_count/2 + 1
            heap_end_index = coefficient_count
            do
                if (heap_root_index > 1) then
                    heap_root_index = heap_root_index - 1
                    saved_coefficient = angular_coefficients(heap_root_index)
                    saved_csf_column = csf_column_indices(heap_root_index)
                    saved_matrix_position = matrix_element_positions(heap_root_index)
                    saved_orbital_label = packed_orbital_labels(heap_root_index)
                else
                    saved_coefficient = angular_coefficients(heap_end_index)
                    saved_csf_column = csf_column_indices(heap_end_index)
                    saved_matrix_position = matrix_element_positions(heap_end_index)
                    saved_orbital_label = packed_orbital_labels(heap_end_index)
                    angular_coefficients(heap_end_index) = angular_coefficients(1)
                    csf_column_indices(heap_end_index) = csf_column_indices(1)
                    matrix_element_positions(heap_end_index) = matrix_element_positions(1)
                    packed_orbital_labels(heap_end_index) = packed_orbital_labels(1)
                    heap_end_index = heap_end_index - 1
                    if (heap_end_index == 1) then
                        angular_coefficients(1) = saved_coefficient
                        csf_column_indices(1) = saved_csf_column
                        matrix_element_positions(1) = saved_matrix_position
                        packed_orbital_labels(1) = saved_orbital_label
                        exit
                    end if
                end if
                heap_parent_index = heap_root_index
                heap_child_index = heap_root_index + heap_root_index
                do while (heap_child_index <= heap_end_index)
                    if (heap_child_index < heap_end_index) then
                        if (packed_orbital_labels(heap_child_index) < packed_orbital_labels(heap_child_index+1)) &
                            & heap_child_index = heap_child_index + 1
                    end if
                    if (saved_orbital_label < packed_orbital_labels(heap_child_index)) then
                        angular_coefficients(heap_parent_index) = angular_coefficients(heap_child_index)
                        csf_column_indices(heap_parent_index) = csf_column_indices(heap_child_index)
                        matrix_element_positions(heap_parent_index) = matrix_element_positions(heap_child_index)
                        packed_orbital_labels(heap_parent_index) = packed_orbital_labels(heap_child_index)
                        heap_parent_index = heap_child_index
                        if (heap_parent_index > heap_end_index/2) exit
                        heap_child_index = 2*heap_parent_index
                    else
                        exit
                    end if
                end do
                angular_coefficients(heap_parent_index) = saved_coefficient
                csf_column_indices(heap_parent_index) = saved_csf_column
                matrix_element_positions(heap_parent_index) = saved_matrix_position
                packed_orbital_labels(heap_parent_index) = saved_orbital_label
            end do

        end if
        call record_stage("sort_heap_order", symmetry_block_index, sort_start_count, &
            int(coefficient_count,int64), mcp_channel_index, "disk")
        write_start_count = stage_clock()
        ! A change of label ends the current group in the shard's channel directory.
        first_group_index = 1
        call next_group(cursor,reuse,mcp_channel_index-30,.true.)
        distinct_integral_count = 0
        do coefficient_index = 2, coefficient_count
            if (packed_orbital_labels(coefficient_index) == packed_orbital_labels(first_group_index)) cycle
            call write_group(first_group_index,coefficient_index-1)
            first_group_index = coefficient_index
        end do
        if (coefficient_count > 0) call write_group(first_group_index,coefficient_count)
        do while (cursor%label > 0)
            call write_retained_group()
        end do
        call record_stage("sort_group_and_write", symmetry_block_index, write_start_count, &
            int(coefficient_count,int64), mcp_channel_index, "disk")
        if (print_details) then
            call ensure_debug_output()
            write (angular_debug_unit, '(/,"From sort_mcp_coefficients:")')
            if (coefficient_count > 0) then
                group_orbital_label = packed_orbital_labels(1)
                first_group_index = 1
                last_group_index = 1
                do coefficient_index = 2, coefficient_count
                    if (packed_orbital_labels(coefficient_index) == group_orbital_label) last_group_index = last_group_index + 1
                    do
                        if (packed_orbital_labels(coefficient_index)==group_orbital_label .and. &
                            & coefficient_index/=coefficient_count) exit
                        saved_orbital_label = group_orbital_label
                        group_contribution_count = last_group_index - first_group_index + 1
                        if (mcp_channel_index == 31) then
                            orbital_a = mod(saved_orbital_label,orbital_index_radix)
                            orbital_b = saved_orbital_label/orbital_index_radix
                            call ensure_debug_output()
                            write (angular_debug_unit, '(" I(",1i2,1a2,",",1i2,1a2,"):")') &
                                orbital_principal_n(orbital_a), orbital_symmetry_labels(orbital_a), &
                                    & orbital_principal_n(orbital_b), &
                                & orbital_symmetry_labels(orbital_b)
                            do group_coefficient_index = first_group_index, last_group_index
                                call ensure_debug_output()
                                write (angular_debug_unit, &
                                    & '("  T_[",1i2,",",1i4,"] = ",es20.12e3)') csf_column_indices(group_coefficient_index), &
                                & matrix_element_positions(group_coefficient_index), angular_coefficients(group_coefficient_index)
                            end do
                        else
                            multipole_rank = mcp_channel_index - 32
                            orbital_d = mod(saved_orbital_label,orbital_index_radix)
                            saved_orbital_label = saved_orbital_label/orbital_index_radix
                            orbital_b = mod(saved_orbital_label,orbital_index_radix)
                            saved_orbital_label = saved_orbital_label/orbital_index_radix
                            orbital_c = mod(saved_orbital_label,orbital_index_radix)
                            orbital_a = saved_orbital_label/orbital_index_radix
                            call ensure_debug_output()
                            write (angular_debug_unit, '(" R^[(",1i2,")] (",1i2,1a2,",",1i2,1a2,";",1i2,1a2,",",1i2,1a2,"):")') &
                                multipole_rank,orbital_principal_n(orbital_a),orbital_symmetry_labels(orbital_a), &
                                    & orbital_principal_n(orbital_b), &
                                & orbital_symmetry_labels(orbital_b),orbital_principal_n(orbital_c), &
                                orbital_symmetry_labels(orbital_c),orbital_principal_n(orbital_d),orbital_symmetry_labels(orbital_d)
                            do group_coefficient_index = first_group_index, last_group_index
                                call ensure_debug_output()
                                write (angular_debug_unit, &
                                & '("  V^[(",1i2,")]_[",1i8,",",1i8,"] = ",es20.12e3)') &
                                multipole_rank, csf_column_indices(group_coefficient_index), matrix_element_positions( &
                                    & group_coefficient_index),angular_coefficients(group_coefficient_index)
                            end do
                        end if
                        group_orbital_label = packed_orbital_labels(coefficient_index)
                        first_group_index = last_group_index + 1
                        last_group_index = first_group_index
                        if (last_group_index /= coefficient_count) exit
                    end do
                end do
            end if
            call ensure_debug_output()
            write (angular_debug_unit, '("  Number of integrals is ",1i4)') distinct_integral_count
        end if
        if (coefficient_count > 0) then
            if (allocated(angular_coefficients)) then
                deallocate(angular_coefficients)
            else
                write(error_unit,'(a)') "sort_mcp_coefficients: angular_coefficients is not allocated"
            end if
            if (associated(csf_column_indices)) then
                deallocate(csf_column_indices)
            else
                write(error_unit,'(a)') "sort_mcp_coefficients: csf_column_indices is not allocated"
            end if
            if (associated(matrix_element_positions)) then
                deallocate(matrix_element_positions)
            else
                write(error_unit,'(a)') "sort_mcp_coefficients: matrix_element_positions is not allocated"
            end if
            if (associated(packed_orbital_labels)) then
                deallocate(packed_orbital_labels)
            else
                write(error_unit,'(a)') "sort_mcp_coefficients: packed_orbital_labels is not allocated"
            end if
        end if

    contains

        subroutine write_retained_group()
            call write_indexed_group(indexed_output,cursor%label,[integer ::],[integer ::],[real(real64) ::], &
                reuse%shard,cursor%entries(cursor%slot))
            distinct_integral_count = distinct_integral_count + 1
            call next_group(cursor,reuse,mcp_channel_index-30,.false.)
        end subroutine

        subroutine write_group(first_coefficient_index, last_coefficient_index)
            integer, intent(in) :: first_coefficient_index, last_coefficient_index
            integer :: label
            label = packed_orbital_labels(first_coefficient_index)
            do while (cursor%label > 0 .and. cursor%label < label)
                call write_retained_group()
            end do
            associate(columns => csf_column_indices(first_coefficient_index:last_coefficient_index), &
                    positions => matrix_element_positions(first_coefficient_index:last_coefficient_index), &
                    values => angular_coefficients(first_coefficient_index:last_coefficient_index))
                if (cursor%label == label) then
                    call write_indexed_group(indexed_output,label,columns,positions,values,reuse%shard, &
                        cursor%entries(cursor%slot))
                    call next_group(cursor,reuse,mcp_channel_index-30,.false.)
                else
                    call write_indexed_group(indexed_output,label,columns,positions,values)
                end if
            end associate
            distinct_integral_count = distinct_integral_count + 1
        end subroutine write_group
    end subroutine sort_mcp_coefficients
end module sort_mcp_coefficients_interface
