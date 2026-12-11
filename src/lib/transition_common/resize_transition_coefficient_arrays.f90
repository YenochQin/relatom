module resize_transition_coefficient_arrays_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: resize_transition_coefficient_arrays
contains

    ! Resize the sort links, paired CSF indices and coefficients for the angular sorter.
    ! resize_mode 1 allocates, 2 doubles capacity while preserving values, and 3 deallocates.
    subroutine resize_transition_coefficient_arrays(coefficient_sort_links, initial_csf_index_workspace, final_csf_indices, &
        & sorted_angular_coefficients, coefficient_capacity, resize_mode)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: error_unit
        use, intrinsic :: iso_fortran_env, only: real64
        implicit none (type, external)

        ! Arguments
        integer, intent(inout) :: coefficient_capacity
        integer , intent(in) :: resize_mode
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
            if (storage_status /= 0) error stop "resize_transition_coefficient_arrays: cannot allocate coefficient_sort_links"
            allocate(initial_csf_index_workspace(coefficient_capacity), stat=storage_status)
            if (storage_status /= 0) error stop "resize_transition_coefficient_arrays: cannot allocate initial_csf_index_workspace"
            allocate(final_csf_indices(coefficient_capacity), stat=storage_status)
            if (storage_status /= 0) error stop "resize_transition_coefficient_arrays: cannot allocate final_csf_indices"
            allocate(sorted_angular_coefficients(coefficient_capacity), stat=storage_status)
            if (storage_status /= 0) error stop "resize_transition_coefficient_arrays: cannot allocate sorted_angular_coefficients"
        case (2)
            new_capacity = 2*coefficient_capacity
            allocate(resized_coefficient_sort_links(new_capacity))
            resized_coefficient_sort_links(:coefficient_capacity) = coefficient_sort_links(:coefficient_capacity)
            call move_alloc(resized_coefficient_sort_links, coefficient_sort_links)
            ! These work arrays are filled after storage for the incoming block is ready.
            deallocate(initial_csf_index_workspace)
            allocate(initial_csf_index_workspace(new_capacity))
            deallocate(final_csf_indices)
            allocate(final_csf_indices(new_capacity))
            deallocate(sorted_angular_coefficients)
            allocate(sorted_angular_coefficients(new_capacity))
            coefficient_capacity = new_capacity
        case (3)
            if (allocated(coefficient_sort_links)) then
                deallocate(coefficient_sort_links)
            else
                write(error_unit,'(a)') "resize_transition_coefficient_arrays: coefficient_sort_links is not allocated"
            end if
            if (allocated(initial_csf_index_workspace)) then
                deallocate(initial_csf_index_workspace)
            else
                write(error_unit,'(a)') "resize_transition_coefficient_arrays: initial_csf_index_workspace is not allocated"
            end if
            if (allocated(final_csf_indices)) then
                deallocate(final_csf_indices)
            else
                write(error_unit,'(a)') "resize_transition_coefficient_arrays: final_csf_indices is not allocated"
            end if
            if (allocated(sorted_angular_coefficients)) then
                deallocate(sorted_angular_coefficients)
            else
                write(error_unit,'(a)') "resize_transition_coefficient_arrays: sorted_angular_coefficients is not allocated"
            end if
        case default
            write (error_unit, *) "resize_transition_coefficient_arrays: Invalid resize_mode = ", resize_mode
            stop
        end select
        return
    end subroutine resize_transition_coefficient_arrays
end module resize_transition_coefficient_arrays_interface
