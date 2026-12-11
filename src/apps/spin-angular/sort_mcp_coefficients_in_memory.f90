module sort_mcp_coefficients_in_memory_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: sort_mcp_coefficients_in_memory
contains

    ! Sort one buffered T or V channel by packed radial-integral label.
    ! Append its block and equal-label groups to the sequential channel file.
    subroutine sort_mcp_coefficients_in_memory(mcp_channel_index,sort_capacity_per_channel,coefficient_count, &
        & distinct_integral_count,print_details, &
        & symmetry_block_index,output_file_prefix)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
        use debug_output_settings, only: angular_debug_unit, ensure_debug_output
        use, intrinsic :: iso_fortran_env, only: real64
        use grasp_parameters,   only: orbital_index_radix
        use orbital_csf_basis,           only: orbital_principal_n, csf_count, orbital_symmetry_labels
        use angular_coefficient_channels, only: channel_coefficients, channel_packed_orbital_labels, &
            & channel_csf_columns, channel_matrix_positions
        use integer_format, only: format_integer
        implicit none (type, external)

        ! Local declarations
        integer :: storage_status
        integer :: mcp_append_unit
        integer :: heap_parent_index, heap_child_index

        ! Arguments
        integer, intent(in) :: mcp_channel_index
        integer, intent(in) :: coefficient_count
        integer, intent(out)  :: distinct_integral_count
        integer, intent(in)   :: symmetry_block_index,sort_capacity_per_channel
        logical, intent(in)   :: print_details
        character, intent(in) :: output_file_prefix*(*)

        ! Local constants

        ! Local declarations
        integer, pointer :: orbital_swap_counts(:)
        integer :: text_length, channel_number_text_length, io_status, coefficient_index, heap_root_index, &
            & heap_end_index, saved_csf_column, saved_matrix_position, &
            & saved_orbital_label, saved_swap_count, group_coefficient_index, group_orbital_label, first_group_index, &
                & last_group_index, &
            & group_contribution_count, orbital_a, orbital_b, multipole_rank, orbital_d, orbital_c, &
            channel_array_index
        real(real64) :: saved_angular_coefficient
        character :: number_text*20, channel_number_text*2
        character (len = len (output_file_prefix) + 3):: file_path

        if(mcp_channel_index == 31) then
            channel_array_index = 1
        else
            channel_array_index = mcp_channel_index - 30
        end if
        call format_integer (coefficient_count, number_text, text_length)
        if (mcp_channel_index > 31) then
            call format_integer (mcp_channel_index - 32, channel_number_text, channel_number_text_length)
            write (output_unit, *) "Sorting "//number_text(1:text_length)//" V(k="// &
                & channel_number_text(1:channel_number_text_length)//&
                ") coefficients ...", mcp_channel_index
        else
            write (output_unit, *) "Sorting "//number_text(1:text_length)//" T coefficients ...", mcp_channel_index
        end if
        call format_integer (mcp_channel_index, channel_number_text, channel_number_text_length)
        if (channel_number_text_length > 2) then
            write (error_unit, *) "sort_mcp_coefficients_in_memory: mcp_channel_index exceeds the two-digit filename limit"
            stop
        end if

        file_path = output_file_prefix//"."//channel_number_text(1:2)

        open(newunit=mcp_append_unit,file=file_path,status="OLD",form="UNFORMATTED", &
            iostat=io_status, position="APPEND")
        if (io_status /= 0) then
            write (error_unit, *) " Error when opening the file ", file_path
            stop
        end if
        if (coefficient_count > 0) then
            if (mcp_channel_index == 33) then
                allocate(orbital_swap_counts(coefficient_count), stat=storage_status)
                if (storage_status /= 0) error stop "sort_mcp_coefficients_in_memory: cannot allocate orbital_swap_counts"
            end if
        end if
        ! Heapsort after Press et al. Move the column, position and coefficient with each label.
        if (mcp_channel_index==33 .and. coefficient_count>1) then

            heap_root_index = coefficient_count/2 + 1
            heap_end_index = coefficient_count
            do
                if (heap_root_index > 1) then
                    heap_root_index = heap_root_index - 1
                    saved_angular_coefficient = channel_coefficients(heap_root_index,channel_array_index)
                    saved_csf_column = channel_csf_columns(heap_root_index,channel_array_index)
                    saved_matrix_position = channel_matrix_positions(heap_root_index,channel_array_index)
                    saved_orbital_label = channel_packed_orbital_labels(heap_root_index,channel_array_index)
                    saved_swap_count = orbital_swap_counts(heap_root_index)
                else
                    saved_angular_coefficient = channel_coefficients(heap_end_index,channel_array_index)
                    saved_csf_column = channel_csf_columns(heap_end_index,channel_array_index)
                    saved_matrix_position = channel_matrix_positions(heap_end_index,channel_array_index)
                    saved_orbital_label = channel_packed_orbital_labels(heap_end_index,channel_array_index)
                    saved_swap_count = orbital_swap_counts(heap_end_index)
                    channel_coefficients(heap_end_index,channel_array_index) = channel_coefficients(1,channel_array_index)
                    channel_csf_columns(heap_end_index,channel_array_index) = channel_csf_columns(1,channel_array_index)
                    channel_matrix_positions(heap_end_index,channel_array_index) = channel_matrix_positions(1,channel_array_index)
                    channel_packed_orbital_labels(heap_end_index,channel_array_index) = channel_packed_orbital_labels(1, &
                        & channel_array_index)
                    orbital_swap_counts(heap_end_index) = orbital_swap_counts(1)
                    heap_end_index = heap_end_index - 1
                    if (heap_end_index == 1) then
                        channel_coefficients(1,channel_array_index) = saved_angular_coefficient
                        channel_csf_columns(1,channel_array_index) = saved_csf_column
                        channel_matrix_positions(1,channel_array_index) = saved_matrix_position
                        channel_packed_orbital_labels(1,channel_array_index) = saved_orbital_label
                        orbital_swap_counts(1) = saved_swap_count
                        exit
                    end if
                end if
                heap_parent_index = heap_root_index
                heap_child_index = heap_root_index + heap_root_index
                do while (heap_child_index <= heap_end_index)
                    if (heap_child_index < heap_end_index) then
                        if (channel_packed_orbital_labels(heap_child_index,channel_array_index) < &
                            & channel_packed_orbital_labels(heap_child_index+1,channel_array_index)) heap_child_index = &
                                & heap_child_index + 1
                    end if
                    if (saved_orbital_label < channel_packed_orbital_labels(heap_child_index,channel_array_index)) then
                        channel_coefficients(heap_parent_index,channel_array_index) = channel_coefficients(heap_child_index, &
                            & channel_array_index)
                        channel_csf_columns(heap_parent_index,channel_array_index) = channel_csf_columns(heap_child_index, &
                            & channel_array_index)
                        channel_matrix_positions(heap_parent_index,channel_array_index) = &
                            & channel_matrix_positions(heap_child_index,channel_array_index)
                        channel_packed_orbital_labels(heap_parent_index,channel_array_index) = &
                            & channel_packed_orbital_labels(heap_child_index,channel_array_index)
                        orbital_swap_counts(heap_parent_index) = orbital_swap_counts(heap_child_index)
                        heap_parent_index = heap_child_index
                        heap_child_index = heap_child_index + heap_child_index
                    else
                        heap_child_index = heap_end_index + 1
                    end if
                end do
                channel_coefficients(heap_parent_index,channel_array_index) = saved_angular_coefficient
                channel_csf_columns(heap_parent_index,channel_array_index) = saved_csf_column
                channel_matrix_positions(heap_parent_index,channel_array_index) = saved_matrix_position
                channel_packed_orbital_labels(heap_parent_index,channel_array_index) = saved_orbital_label
                orbital_swap_counts(heap_parent_index) = saved_swap_count
            end do

        else if (mcp_channel_index/=33 .and. coefficient_count>1) then
            ! Heapsort after Press et al. Move the column, position and coefficient with each label.
            heap_root_index = coefficient_count/2 + 1
            heap_end_index = coefficient_count
            do
                if (heap_root_index > 1) then
                    heap_root_index = heap_root_index - 1
                    saved_angular_coefficient = channel_coefficients(heap_root_index,channel_array_index)
                    saved_csf_column = channel_csf_columns(heap_root_index,channel_array_index)
                    saved_matrix_position = channel_matrix_positions(heap_root_index,channel_array_index)
                    saved_orbital_label = channel_packed_orbital_labels(heap_root_index,channel_array_index)
                else
                    saved_angular_coefficient = channel_coefficients(heap_end_index,channel_array_index)
                    saved_csf_column = channel_csf_columns(heap_end_index,channel_array_index)
                    saved_matrix_position = channel_matrix_positions(heap_end_index,channel_array_index)
                    saved_orbital_label = channel_packed_orbital_labels(heap_end_index,channel_array_index)
                    channel_coefficients(heap_end_index,channel_array_index) = channel_coefficients(1,channel_array_index)
                    channel_csf_columns(heap_end_index,channel_array_index) = channel_csf_columns(1,channel_array_index)
                    channel_matrix_positions(heap_end_index,channel_array_index) = channel_matrix_positions(1,channel_array_index)
                    channel_packed_orbital_labels(heap_end_index,channel_array_index) = channel_packed_orbital_labels(1, &
                        & channel_array_index)
                    heap_end_index = heap_end_index - 1
                    if (heap_end_index == 1) then
                        channel_coefficients(1,channel_array_index) = saved_angular_coefficient
                        channel_csf_columns(1,channel_array_index) = saved_csf_column
                        channel_matrix_positions(1,channel_array_index) = saved_matrix_position
                        channel_packed_orbital_labels(1,channel_array_index) = saved_orbital_label
                        exit
                    end if
                end if
                heap_parent_index = heap_root_index
                heap_child_index = heap_root_index + heap_root_index
                do while (heap_child_index <= heap_end_index)
                    if (heap_child_index < heap_end_index) then
                        if (channel_packed_orbital_labels(heap_child_index,channel_array_index) < &
                            & channel_packed_orbital_labels(heap_child_index+1,channel_array_index)) heap_child_index = &
                                & heap_child_index + 1
                    end if
                    if (saved_orbital_label < channel_packed_orbital_labels(heap_child_index,channel_array_index)) then
                        channel_coefficients(heap_parent_index,channel_array_index) = channel_coefficients(heap_child_index, &
                            & channel_array_index)
                        channel_csf_columns(heap_parent_index,channel_array_index) = channel_csf_columns(heap_child_index, &
                            & channel_array_index)
                        channel_matrix_positions(heap_parent_index,channel_array_index) = &
                            & channel_matrix_positions(heap_child_index,channel_array_index)
                        channel_packed_orbital_labels(heap_parent_index,channel_array_index) = &
                            & channel_packed_orbital_labels(heap_child_index,channel_array_index)
                        heap_parent_index = heap_child_index
                        heap_child_index = heap_child_index + heap_child_index
                    else
                        heap_child_index = heap_end_index + 1
                    end if
                end do
                channel_coefficients(heap_parent_index,channel_array_index) = saved_angular_coefficient
                channel_csf_columns(heap_parent_index,channel_array_index) = saved_csf_column
                channel_matrix_positions(heap_parent_index,channel_array_index) = saved_matrix_position
                channel_packed_orbital_labels(heap_parent_index,channel_array_index) = saved_orbital_label
            end do

        end if
        ! Append the block header after the channel-wide header written at startup.
        write (mcp_append_unit) "MCP", symmetry_block_index, csf_count, coefficient_count
        ! Each group stores its label and count, then (column, sparse position, coefficient) triples.
        if (coefficient_count > 0) then
            group_orbital_label = channel_packed_orbital_labels(1,channel_array_index)
            first_group_index = 1
            last_group_index = 1
            distinct_integral_count = 1
            do coefficient_index = 2, coefficient_count
                if (channel_packed_orbital_labels(coefficient_index,channel_array_index) == group_orbital_label) then
                    last_group_index = last_group_index + 1
                else
                    write (mcp_append_unit) group_orbital_label, last_group_index - first_group_index + 1
                    write (mcp_append_unit) (channel_csf_columns(group_coefficient_index,channel_array_index), &
                        & channel_matrix_positions(group_coefficient_index, &
                        & channel_array_index),channel_coefficients( &
                        & group_coefficient_index,channel_array_index), &
                        group_coefficient_index=first_group_index,last_group_index)

                    distinct_integral_count = distinct_integral_count + 1
                    group_orbital_label = channel_packed_orbital_labels(coefficient_index,channel_array_index)
                    first_group_index = last_group_index + 1
                    last_group_index = first_group_index
                end if
            end do
            if (first_group_index <= coefficient_count) then
                write (mcp_append_unit) group_orbital_label, coefficient_count - first_group_index + 1
                write (mcp_append_unit) (channel_csf_columns(group_coefficient_index,channel_array_index), &
                    & channel_matrix_positions(group_coefficient_index, &
                    & channel_array_index),channel_coefficients(group_coefficient_index, &
                    & channel_array_index),       &
                    group_coefficient_index=first_group_index,coefficient_count)

            end if
        else
            distinct_integral_count = 0
        end if
        ! A zero label and count terminate this block, including an empty channel.
        write (mcp_append_unit) 0, 0
        close(mcp_append_unit)
        if (print_details) then
            call ensure_debug_output()
            write (angular_debug_unit, '(/,"From sort_mcp_coefficients_in_memory:")')
            write (output_unit, '(/,"From sort_mcp_coefficients_in_memory:")')
            if (coefficient_count > 0) then
                group_orbital_label = channel_packed_orbital_labels(1,channel_array_index)
                first_group_index = 1
                last_group_index = 1
                do coefficient_index = 2, coefficient_count
                    if (channel_packed_orbital_labels(coefficient_index, &
                        & channel_array_index) == group_orbital_label) last_group_index = last_group_index + 1
                    do
                        if (channel_packed_orbital_labels(coefficient_index, &
                            & channel_array_index)==group_orbital_label .and. coefficient_index/=coefficient_count) exit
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
                                    & '("  T_[",1i2,",",1i4,"] = ",es20.12e3)') channel_csf_columns(group_coefficient_index, &
                                    & channel_array_index), &
                                    & channel_matrix_positions(group_coefficient_index,channel_array_index),       &
                                    channel_coefficients(group_coefficient_index,channel_array_index)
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
                                multipole_rank, orbital_principal_n(orbital_a), orbital_symmetry_labels(orbital_a), &
                                    & orbital_principal_n(orbital_b), &
                                & orbital_symmetry_labels(orbital_b), orbital_principal_n(orbital_c), orbital_symmetry_labels&
                                (orbital_c), orbital_principal_n(orbital_d), orbital_symmetry_labels(orbital_d)
                            do group_coefficient_index = first_group_index, last_group_index
                                call ensure_debug_output()
                                write (angular_debug_unit, '("  V^[(",1i2,")]_[",1i8,",",1i8,"] = ",es20.12e3)') &
                                    multipole_rank,channel_csf_columns(group_coefficient_index,channel_array_index), &
                                        & channel_matrix_positions(group_coefficient_index, &
                                        & channel_array_index),     &
                                    channel_coefficients(group_coefficient_index,channel_array_index)
                            end do
                        end if
                        group_orbital_label = channel_packed_orbital_labels(coefficient_index,channel_array_index)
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
            if (mcp_channel_index == 33) then
                if (associated(orbital_swap_counts)) then
                    deallocate(orbital_swap_counts)
                else
                    write(error_unit,'(a)') "sort_mcp_coefficients_in_memory: orbital_swap_counts is not allocated"
                end if
            end if
        end if

        return
    end subroutine sort_mcp_coefficients_in_memory
end module sort_mcp_coefficients_in_memory_interface
