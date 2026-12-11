module resize_transition_label_arrays_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: resize_transition_label_arrays
contains

    ! Resize the integral tree and the arrays that hold its ordered labels and inclusive end offsets.
    ! resize_mode 1 allocates, 2 doubles capacity while preserving values, and 3 deallocates.
    subroutine resize_transition_label_arrays(first_coefficient_indices, node_integral_labels, parent_nodes, &
        & left_child_nodes, coefficient_end_offsets, right_child_nodes, sorted_integral_labels, &
        label_capacity, resize_mode)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: error_unit
        implicit none (type, external)

        ! Arguments
        integer, intent(inout) :: label_capacity
        integer , intent(in) :: resize_mode
        integer, allocatable :: first_coefficient_indices(:), node_integral_labels(:), parent_nodes(:), left_child_nodes(:), &
            coefficient_end_offsets(:), right_child_nodes(:), sorted_integral_labels(:)

        ! Local declarations
        integer :: storage_status
        integer :: new_capacity
        integer, allocatable :: resized_first_coefficient_indices(:)
        integer, allocatable :: resized_node_integral_labels(:)
        integer, allocatable :: resized_parent_nodes(:)
        integer, allocatable :: resized_left_child_nodes(:)
        integer, allocatable :: resized_right_child_nodes(:)

        select case (resize_mode)
        case (1)
            label_capacity = 64
            allocate(first_coefficient_indices(label_capacity), stat=storage_status)
            if (storage_status /= 0) error stop "resize_transition_label_arrays: cannot allocate first_coefficient_indices"
            allocate(node_integral_labels(label_capacity), stat=storage_status)
            if (storage_status /= 0) error stop "resize_transition_label_arrays: cannot allocate node_integral_labels"
            allocate(parent_nodes(label_capacity), stat=storage_status)
            if (storage_status /= 0) error stop "resize_transition_label_arrays: cannot allocate parent_nodes"
            allocate(left_child_nodes(label_capacity), stat=storage_status)
            if (storage_status /= 0) error stop "resize_transition_label_arrays: cannot allocate left_child_nodes"
            allocate(coefficient_end_offsets(label_capacity), stat=storage_status)
            if (storage_status /= 0) error stop "resize_transition_label_arrays: cannot allocate coefficient_end_offsets"
            allocate(right_child_nodes(label_capacity), stat=storage_status)
            if (storage_status /= 0) error stop "resize_transition_label_arrays: cannot allocate right_child_nodes"
            allocate(sorted_integral_labels(label_capacity), stat=storage_status)
            if (storage_status /= 0) error stop "resize_transition_label_arrays: cannot allocate sorted_integral_labels"
        case (2)
            new_capacity = 2*label_capacity
            allocate(resized_first_coefficient_indices(new_capacity))
            resized_first_coefficient_indices(:label_capacity) = first_coefficient_indices(:label_capacity)
            call move_alloc(resized_first_coefficient_indices, first_coefficient_indices)
            allocate(resized_node_integral_labels(new_capacity))
            resized_node_integral_labels(:label_capacity) = node_integral_labels(:label_capacity)
            call move_alloc(resized_node_integral_labels, node_integral_labels)
            allocate(resized_parent_nodes(new_capacity))
            resized_parent_nodes(:label_capacity) = parent_nodes(:label_capacity)
            call move_alloc(resized_parent_nodes, parent_nodes)
            allocate(resized_left_child_nodes(new_capacity))
            resized_left_child_nodes(:label_capacity) = left_child_nodes(:label_capacity)
            call move_alloc(resized_left_child_nodes, left_child_nodes)
            allocate(resized_right_child_nodes(new_capacity))
            resized_right_child_nodes(:label_capacity) = right_child_nodes(:label_capacity)
            call move_alloc(resized_right_child_nodes, right_child_nodes)
            ! These work arrays are filled after storage for the incoming block is ready.
            deallocate(coefficient_end_offsets)
            allocate(coefficient_end_offsets(new_capacity))
            deallocate(sorted_integral_labels)
            allocate(sorted_integral_labels(new_capacity))
            label_capacity = new_capacity
        case (3)
            if (allocated(first_coefficient_indices)) then
                deallocate(first_coefficient_indices)
            else
                write(error_unit,'(a)') "resize_transition_label_arrays: first_coefficient_indices is not allocated"
            end if
            if (allocated(node_integral_labels)) then
                deallocate(node_integral_labels)
            else
                write(error_unit,'(a)') "resize_transition_label_arrays: node_integral_labels is not allocated"
            end if
            if (allocated(parent_nodes)) then
                deallocate(parent_nodes)
            else
                write(error_unit,'(a)') "resize_transition_label_arrays: parent_nodes is not allocated"
            end if
            if (allocated(left_child_nodes)) then
                deallocate(left_child_nodes)
            else
                write(error_unit,'(a)') "resize_transition_label_arrays: left_child_nodes is not allocated"
            end if
            if (allocated(coefficient_end_offsets)) then
                deallocate(coefficient_end_offsets)
            else
                write(error_unit,'(a)') "resize_transition_label_arrays: coefficient_end_offsets is not allocated"
            end if
            if (allocated(right_child_nodes)) then
                deallocate(right_child_nodes)
            else
                write(error_unit,'(a)') "resize_transition_label_arrays: right_child_nodes is not allocated"
            end if
            if (allocated(sorted_integral_labels)) then
                deallocate(sorted_integral_labels)
            else
                write(error_unit,'(a)') "resize_transition_label_arrays: sorted_integral_labels is not allocated"
            end if
        case default
            write (error_unit, *) "resize_transition_label_arrays: Invalid resize_mode = ", resize_mode
            stop
        end select
        return
    end subroutine resize_transition_label_arrays
end module resize_transition_label_arrays_interface
