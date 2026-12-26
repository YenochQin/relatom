module resize_transition_label_arrays_interface
    use transition_angular_cache, only: check_transition_allocation
    implicit none (type, external)

    ! Module interface
    private
    public :: resize_transition_label_arrays
contains

    ! Resize the integral tree and the arrays that hold its ordered labels and inclusive end offsets.
    ! resize_mode 1 allocates, 2 doubles capacity while preserving values, and local arrays are released by the sorter on return.
    subroutine resize_transition_label_arrays(first_coefficient_indices, node_integral_labels, parent_nodes, &
        & left_child_nodes, coefficient_end_offsets, right_child_nodes, sorted_integral_labels, &
        label_capacity, resize_mode, output)
        ! Module dependencies
        use binary_stream_writer, only: stream_writer, require_stream
        implicit none (type, external)

        ! Arguments
        integer, intent(inout) :: label_capacity
        integer, intent(in) :: resize_mode
        type(stream_writer), intent(inout) :: output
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
            call check_transition_allocation(storage_status,output)
            allocate(node_integral_labels(label_capacity), stat=storage_status)
            call check_transition_allocation(storage_status,output)
            allocate(parent_nodes(label_capacity), stat=storage_status)
            call check_transition_allocation(storage_status,output)
            allocate(left_child_nodes(label_capacity), stat=storage_status)
            call check_transition_allocation(storage_status,output)
            allocate(coefficient_end_offsets(label_capacity), stat=storage_status)
            call check_transition_allocation(storage_status,output)
            allocate(right_child_nodes(label_capacity), stat=storage_status)
            call check_transition_allocation(storage_status,output)
            allocate(sorted_integral_labels(label_capacity), stat=storage_status)
            call check_transition_allocation(storage_status,output)
        case (2)
            if (label_capacity > shiftr(huge(0),1)) then
                call output%fail("Resize transition arrays","Integer capacity exceeded")
                call require_stream(output)
            end if
            new_capacity = 2*label_capacity
            allocate(resized_first_coefficient_indices(new_capacity),stat=storage_status)
            call check_transition_allocation(storage_status,output)
            resized_first_coefficient_indices(:label_capacity) = first_coefficient_indices(:label_capacity)
            call move_alloc(resized_first_coefficient_indices, first_coefficient_indices)
            allocate(resized_node_integral_labels(new_capacity),stat=storage_status)
            call check_transition_allocation(storage_status,output)
            resized_node_integral_labels(:label_capacity) = node_integral_labels(:label_capacity)
            call move_alloc(resized_node_integral_labels, node_integral_labels)
            allocate(resized_parent_nodes(new_capacity),stat=storage_status)
            call check_transition_allocation(storage_status,output)
            resized_parent_nodes(:label_capacity) = parent_nodes(:label_capacity)
            call move_alloc(resized_parent_nodes, parent_nodes)
            allocate(resized_left_child_nodes(new_capacity),stat=storage_status)
            call check_transition_allocation(storage_status,output)
            resized_left_child_nodes(:label_capacity) = left_child_nodes(:label_capacity)
            call move_alloc(resized_left_child_nodes, left_child_nodes)
            allocate(resized_right_child_nodes(new_capacity),stat=storage_status)
            call check_transition_allocation(storage_status,output)
            resized_right_child_nodes(:label_capacity) = right_child_nodes(:label_capacity)
            call move_alloc(resized_right_child_nodes, right_child_nodes)
            ! These work arrays are filled after storage for the incoming block is ready.
            deallocate(coefficient_end_offsets)
            allocate(coefficient_end_offsets(new_capacity),stat=storage_status)
            call check_transition_allocation(storage_status,output)
            deallocate(sorted_integral_labels)
            allocate(sorted_integral_labels(new_capacity),stat=storage_status)
            call check_transition_allocation(storage_status,output)
            label_capacity = new_capacity
        case default
            call output%fail("Resize transition arrays","Invalid resize mode")
            call require_stream(output)
        end select
    end subroutine resize_transition_label_arrays
end module resize_transition_label_arrays_interface
