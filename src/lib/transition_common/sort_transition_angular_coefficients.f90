module sort_transition_angular_coefficients_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: sort_transition_angular_coefficients
contains

    ! Group a block pair's angular coefficients by packed orbital pair using a binary tree.
    ! Build links from the labels on the first pass, then reread the scratch records to fill the sorted arrays.
    subroutine sort_transition_angular_coefficients(coefficient_scratch_unit, transition_angular_unit, print_details, &
        & initial_block_index, final_block_index, process_layout)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: iostat_end, error_unit
        use debug_output_settings, only: angular_debug_unit, ensure_debug_output
        use, intrinsic :: iso_fortran_env, only: real64
        use grasp_parameters,   only: orbital_index_radix
        use orbital_csf_basis, only: orbital_count, orbital_principal_n, orbital_symmetry_labels
        use transition_matrix_workspace, only: requested_multipole_count

        ! Procedure interfaces
        use resize_transition_label_arrays_interface, only: resize_transition_label_arrays
        use resize_transition_coefficient_arrays_interface, only: resize_transition_coefficient_arrays
        implicit none (type, external)

        ! Arguments
        integer :: record_entry_index, sorted_coefficient_index, source_coefficient_index, integral_index, sorted_integral_index
        integer, intent(in) :: coefficient_scratch_unit
        integer, intent(in) :: transition_angular_unit
        integer, intent(in) :: initial_block_index
        integer, intent(in) :: final_block_index
        logical, intent(in) :: print_details
        integer, optional, intent(in) :: process_layout(2)  ! MPI process count and rank

        ! Local constants
        integer, parameter :: nca = 65536

        ! Local declarations
        integer :: storage_status
        integer, allocatable :: node_integral_labels(:), right_child_nodes(:), left_child_nodes(:), &
            & first_coefficient_indices(:), coefficient_sort_links(:), parent_nodes(:), coefficient_end_offsets(:), &
            & sorted_integral_labels(:), &
            record_integral_labels(:), initial_csf_index_workspace(:), final_csf_indices(:)
        real(real64), allocatable :: sorted_angular_coefficients(:), record_coefficients(:)
        integer :: total_coefficient_count, distinct_integral_count, record_capacity, label_capacity, coefficient_capacity, &
            & initial_csf_index, final_csf_index, record_coefficient_count, tree_node_index, coefficient_position, &
                tree_node_count, &
            record_coefficient_index, packed_integral_label, child_node_index, linked_coefficient_index, &
                original_coefficient_index, &
                & first_coefficient_index, last_coefficient_index, integral_coefficient_count, initial_orbital_index, &
                    final_orbital_index
        integer :: io_status
        character(len=256) :: io_message
        logical :: tree_is_empty
        rewind (coefficient_scratch_unit)
        ! Initialize
        tree_is_empty = .true.
        total_coefficient_count = 0
        distinct_integral_count = 0
        ! Initial allocation of storage to local arrays
        record_capacity = 1
        allocate(record_integral_labels(record_capacity), stat=storage_status)
        if (storage_status /= 0) error stop "sort_transition_angular_coefficients: cannot allocate record_integral_labels"
        allocate(record_coefficients(record_capacity), stat=storage_status)
        if (storage_status /= 0) error stop "sort_transition_angular_coefficients: cannot allocate record_coefficients"
        call resize_transition_label_arrays (first_coefficient_indices, node_integral_labels, parent_nodes, &
            & left_child_nodes, coefficient_end_offsets, right_child_nodes, sorted_integral_labels, &
            label_capacity, 1)
        call resize_transition_coefficient_arrays (coefficient_sort_links, initial_csf_index_workspace, final_csf_indices, &
            & sorted_angular_coefficients, coefficient_capacity, 1)
        coefficient_position = 0
        do
            read (coefficient_scratch_unit, iostat=io_status, iomsg=io_message) initial_csf_index, final_csf_index, &
                & record_coefficient_count
            if (io_status == iostat_end) exit
            if (io_status /= 0) error stop trim(io_message)
            if (record_coefficient_count > record_capacity) then
                deallocate(record_integral_labels, record_coefficients)
                allocate(record_integral_labels(record_coefficient_count), record_coefficients(record_coefficient_count))
                record_capacity = record_coefficient_count
            end if
            read (coefficient_scratch_unit, iostat=io_status) (record_integral_labels(record_entry_index), &
                record_coefficients(record_entry_index),record_entry_index=1, &
                & record_coefficient_count)
            if (io_status /= 0) then
                write (error_unit, *) "sort_transition_angular_coefficients: Error reading CSF-based file."
                stop
            end if
            if (initial_csf_index==0 .or. final_csf_index==0 .or. record_coefficient_count==0) cycle

            record_coefficient_index = 0
            if (tree_is_empty) then
                ! Find the first nonzero element and initialize the tree.
                do record_coefficient_index = 1, record_coefficient_count
                    if (record_integral_labels(record_coefficient_index) /= 0) exit
                end do
                if (record_coefficient_index > record_coefficient_count) cycle
                node_integral_labels(1) = record_integral_labels(record_coefficient_index)
                right_child_nodes(1) = 0
                left_child_nodes(1) = 0
                first_coefficient_indices(1) = 1
                coefficient_sort_links(1) = 0
                parent_nodes(1) = 0
                coefficient_position = 1
                tree_node_count = 1
                tree_is_empty = .false.
            end if

            ! Add each remaining nonzero element to the integral tree.
            do record_coefficient_index = record_coefficient_index + 1, record_coefficient_count
                packed_integral_label = record_integral_labels(record_coefficient_index)
                if (packed_integral_label == 0) cycle

                coefficient_position = coefficient_position + 1
                if (coefficient_position > coefficient_capacity) call resize_transition_coefficient_arrays &
                    (coefficient_sort_links, &
                    & initial_csf_index_workspace, final_csf_indices, sorted_angular_coefficients, coefficient_capacity, 2)
                tree_node_index = 1
                do while (packed_integral_label /= node_integral_labels(tree_node_index))
                    if (packed_integral_label > node_integral_labels(tree_node_index)) then
                        child_node_index = left_child_nodes(tree_node_index)
                    else
                        child_node_index = right_child_nodes(tree_node_index)
                    end if
                    if (child_node_index == 0) exit
                    tree_node_index = child_node_index
                end do

                if (packed_integral_label == node_integral_labels(tree_node_index)) then
                    ! Append this CSF pair to the existing integral.
                    linked_coefficient_index = first_coefficient_indices(tree_node_index)
                    do while (coefficient_sort_links(linked_coefficient_index) /= 0)
                        linked_coefficient_index = coefficient_sort_links(linked_coefficient_index)
                    end do
                    coefficient_sort_links(linked_coefficient_index) = coefficient_position
                else
                    tree_node_count = tree_node_count + 1
                    if (tree_node_count > label_capacity) call resize_transition_label_arrays (first_coefficient_indices, &
                        & node_integral_labels, parent_nodes, left_child_nodes, coefficient_end_offsets, &
                        right_child_nodes, sorted_integral_labels, label_capacity, 2)
                    if (packed_integral_label > node_integral_labels(tree_node_index)) then
                        left_child_nodes(tree_node_index) = tree_node_count
                    else
                        right_child_nodes(tree_node_index) = tree_node_count
                    end if
                    parent_nodes(tree_node_count) = tree_node_index
                    right_child_nodes(tree_node_count) = 0
                    left_child_nodes(tree_node_count) = 0
                    first_coefficient_indices(tree_node_count) = coefficient_position
                    node_integral_labels(tree_node_count) = packed_integral_label
                end if
                coefficient_sort_links(coefficient_position) = 0
            end do
        end do

        if (.not. tree_is_empty) then
            ! Unpack the tree in ascending order of integral label.
            total_coefficient_count = coefficient_position
            distinct_integral_count = tree_node_count
            sorted_integral_index = 0
            coefficient_position = 0
            tree_node_index = 1
            do while (right_child_nodes(tree_node_index) /= 0)
                tree_node_index = right_child_nodes(tree_node_index)
            end do
            do while (tree_node_index /= 0)
                if (node_integral_labels(tree_node_index) == 0) then
                    tree_node_index = parent_nodes(tree_node_index)
                    cycle
                end if
                sorted_integral_index = sorted_integral_index + 1
                sorted_integral_labels(sorted_integral_index) = node_integral_labels(tree_node_index)
                source_coefficient_index = first_coefficient_indices(tree_node_index)
                do while (source_coefficient_index /= 0)
                    coefficient_position = coefficient_position + 1
                    initial_csf_index_workspace(coefficient_position) = source_coefficient_index
                    source_coefficient_index = coefficient_sort_links(source_coefficient_index)
                end do
                coefficient_end_offsets(sorted_integral_index) = coefficient_position
                node_integral_labels(tree_node_index) = 0

                if (left_child_nodes(tree_node_index) == 0) then
                    tree_node_index = parent_nodes(tree_node_index)
                else
                    tree_node_index = left_child_nodes(tree_node_index)
                    do while (right_child_nodes(tree_node_index) /= 0)
                        tree_node_index = right_child_nodes(tree_node_index)
                    end do
                end if
            end do

            ! Invert the CSF/coefficient pointers to obtain their sorted positions.
            do sorted_coefficient_index = 1, total_coefficient_count
                source_coefficient_index = initial_csf_index_workspace(sorted_coefficient_index)
                coefficient_sort_links(source_coefficient_index) = sorted_coefficient_index
            end do

            ! Read the CSF pairs and coefficients into the sorted list.
            original_coefficient_index = 0
            rewind (coefficient_scratch_unit)
            do
                read (coefficient_scratch_unit, iostat=io_status, iomsg=io_message) initial_csf_index, final_csf_index, &
                    & record_coefficient_count
                if (io_status == iostat_end) exit
                if (io_status /= 0) error stop trim(io_message)
                if (initial_csf_index==0 .or. final_csf_index==0 .or. record_coefficient_count==0) cycle
                read (coefficient_scratch_unit) (record_integral_labels(record_entry_index), &
                    record_coefficients(record_entry_index),record_entry_index=1,record_coefficient_count)
                do record_entry_index = 1, record_coefficient_count
                    if (record_integral_labels(record_entry_index) == 0) cycle
                    original_coefficient_index = original_coefficient_index + 1
                    sorted_coefficient_index = coefficient_sort_links(original_coefficient_index)
                    initial_csf_index_workspace(sorted_coefficient_index) = initial_csf_index
                    final_csf_indices(sorted_coefficient_index) = final_csf_index
                    sorted_angular_coefficients(sorted_coefficient_index) = record_coefficients(record_entry_index)
                end do
            end do
        end if
        rewind (coefficient_scratch_unit)
        ! A block pair stores its header followed by each label's count and packed CSF/coefficient records.
        if (present(process_layout)) then
            write (transition_angular_unit) initial_block_index, final_block_index, orbital_count, &
                requested_multipole_count, process_layout
        else
            write (transition_angular_unit) initial_block_index, final_block_index, orbital_count, requested_multipole_count
        end if
        write (transition_angular_unit) distinct_integral_count
        if (total_coefficient_count /= 0) then
            if (print_details) then
                call ensure_debug_output()
                write (angular_debug_unit, '(/,/,"  k"/," d  (rs)  Coefficients:"/,"  ab"/,/,/,&
                    &"    a     b          r         s  Coefficient"/)')
            end if
            first_coefficient_index = 1
            do integral_index = 1, distinct_integral_count
                last_coefficient_index = coefficient_end_offsets(integral_index)
                integral_coefficient_count = last_coefficient_index - first_coefficient_index + 1
                write (transition_angular_unit) sorted_integral_labels(integral_index), integral_coefficient_count
                if (print_details) then
                    initial_orbital_index = sorted_integral_labels(integral_index)/orbital_index_radix
                    final_orbital_index = mod(sorted_integral_labels(integral_index),orbital_index_radix)
                    call ensure_debug_output()
                    write (angular_debug_unit, '(2(2x,i2,a2))') &
                        orbital_principal_n(initial_orbital_index), orbital_symmetry_labels(initial_orbital_index), &
                            orbital_principal_n(final_orbital_index), &
                        & orbital_symmetry_labels(final_orbital_index)
                end if
                write (transition_angular_unit) &
                    & (initial_csf_index_workspace(coefficient_position),final_csf_indices(coefficient_position), &
                        sorted_angular_coefficients(coefficient_position),coefficient_position= &
                        & first_coefficient_index,last_coefficient_index)
                if (print_details) then
                    do coefficient_position = first_coefficient_index, last_coefficient_index
                        final_csf_index = final_csf_indices(coefficient_position)
                        initial_csf_index = initial_csf_index_workspace(coefficient_position)
                        call ensure_debug_output()
                        write (angular_debug_unit, '(14x,1i6,2x,1i6,2x,1es23.15e3)') initial_csf_index, final_csf_index, &
                            & sorted_angular_coefficients(coefficient_position)
                    end do
                end if
                first_coefficient_index = last_coefficient_index + 1
            end do
        end if
        ! Deallocate storage for local arrays
        if (allocated(record_integral_labels)) then
            deallocate(record_integral_labels)
        else
            write(error_unit,'(a)') "sort_transition_angular_coefficients: record_integral_labels is not allocated"
        end if
        if (allocated(record_coefficients)) then
            deallocate(record_coefficients)
        else
            write(error_unit,'(a)') "sort_transition_angular_coefficients: record_coefficients is not allocated"
        end if
        call resize_transition_label_arrays (first_coefficient_indices, node_integral_labels, parent_nodes, &
            & left_child_nodes, coefficient_end_offsets, right_child_nodes, sorted_integral_labels, &
            label_capacity, 3)
        call resize_transition_coefficient_arrays (coefficient_sort_links, initial_csf_index_workspace, final_csf_indices, &
            & sorted_angular_coefficients, coefficient_capacity, 3)
        return
    end subroutine sort_transition_angular_coefficients
end module sort_transition_angular_coefficients_interface
