module resize_transition_coefficient_arrays_interface
    use transition_angular_cache, only: check_transition_allocation
    implicit none (type, external)

    ! Module interface
    private
    public :: resize_transition_coefficient_arrays
contains

    ! Resize the sort links, paired CSF indices and coefficients for the angular sorter.
    ! resize_mode 1 allocates, 2 doubles capacity while preserving values, and local arrays are released by the sorter on return.
    subroutine resize_transition_coefficient_arrays(coefficient_sort_links, initial_csf_index_workspace, final_csf_indices, &
        & sorted_angular_coefficients, coefficient_capacity, resize_mode, output)
        ! Module dependencies
        use binary_stream_writer, only: stream_writer, require_stream
        use, intrinsic :: iso_fortran_env, only: real64
        implicit none (type, external)

        ! Arguments
        integer, intent(inout) :: coefficient_capacity
        integer, intent(in) :: resize_mode
        type(stream_writer), intent(inout) :: output
        integer, allocatable :: coefficient_sort_links(:), initial_csf_index_workspace(:), final_csf_indices(:)
        real(real64), allocatable :: sorted_angular_coefficients(:)

        ! Local declarations
        integer :: storage_status
        integer :: new_capacity
        integer, allocatable :: resized_coefficient_sort_links(:)

        select case (resize_mode)
        case (1)
            coefficient_capacity = 64
            allocate(coefficient_sort_links(coefficient_capacity), stat=storage_status)
            call check_transition_allocation(storage_status,output)
            allocate(initial_csf_index_workspace(coefficient_capacity), stat=storage_status)
            call check_transition_allocation(storage_status,output)
            allocate(final_csf_indices(coefficient_capacity), stat=storage_status)
            call check_transition_allocation(storage_status,output)
            allocate(sorted_angular_coefficients(coefficient_capacity), stat=storage_status)
            call check_transition_allocation(storage_status,output)
        case (2)
            if (coefficient_capacity > shiftr(huge(0),1)) then
                call output%fail("Resize transition arrays","Integer capacity exceeded")
                call require_stream(output)
            end if
            new_capacity = 2*coefficient_capacity
            allocate(resized_coefficient_sort_links(new_capacity),stat=storage_status)
            call check_transition_allocation(storage_status,output)
            resized_coefficient_sort_links(:coefficient_capacity) = coefficient_sort_links(:coefficient_capacity)
            call move_alloc(resized_coefficient_sort_links, coefficient_sort_links)
            ! These work arrays are filled after storage for the incoming block is ready.
            deallocate(initial_csf_index_workspace)
            allocate(initial_csf_index_workspace(new_capacity),stat=storage_status)
            call check_transition_allocation(storage_status,output)
            deallocate(final_csf_indices)
            allocate(final_csf_indices(new_capacity),stat=storage_status)
            call check_transition_allocation(storage_status,output)
            deallocate(sorted_angular_coefficients)
            allocate(sorted_angular_coefficients(new_capacity),stat=storage_status)
            call check_transition_allocation(storage_status,output)
            coefficient_capacity = new_capacity
        case default
            call output%fail("Resize transition arrays","Invalid resize mode")
            call require_stream(output)
        end select
    end subroutine resize_transition_coefficient_arrays
end module resize_transition_coefficient_arrays_interface
