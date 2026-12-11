module resize_transition_matrix_arrays_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: resize_transition_matrix_arrays
contains

    ! Resize the packed integral labels, coefficient offsets and the parallel matrix work arrays.
    ! Growth preserves the loaded labels and offsets, including space for the final offset sentinel.
    subroutine resize_transition_matrix_arrays(cached_first_orbital_indices, cached_second_orbital_indices, &
        cached_forward_babushkin_elements, cached_reverse_babushkin_elements, &
        cached_forward_coulomb_elements, cached_reverse_coulomb_elements, &
        cached_forward_magnetic_elements, cached_reverse_magnetic_elements, lab, nptr, &
        matrix_element_capacity, resize_mode, populated)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: error_unit
        use, intrinsic :: iso_fortran_env, only: real64
        implicit none (type, external)

        ! Arguments
        integer  :: matrix_element_capacity
        integer , intent(in) :: resize_mode
        integer, allocatable :: cached_first_orbital_indices(:), cached_second_orbital_indices(:), lab(:), nptr(:)
        real(real64), allocatable :: cached_forward_babushkin_elements(:), cached_reverse_babushkin_elements(:), &
            cached_forward_coulomb_elements(:), cached_reverse_coulomb_elements(:), &
            cached_forward_magnetic_elements(:), cached_reverse_magnetic_elements(:)

        integer, optional, intent(in) :: populated

        ! Local declarations
        integer :: storage_status
        integer :: new_capacity
        integer :: used
        integer, allocatable :: resized_lab(:)
        integer, allocatable :: resized_nptr(:)

        select case (resize_mode)
        case (1)
            matrix_element_capacity = 1
            allocate(cached_first_orbital_indices(matrix_element_capacity), stat=storage_status)
            if (storage_status /= 0) error stop "resize_transition_matrix_arrays: cannot allocate cached_first_orbital_indices"
            allocate(cached_second_orbital_indices(matrix_element_capacity), stat=storage_status)
            if (storage_status /= 0) error stop "resize_transition_matrix_arrays: cannot allocate cached_second_orbital_indices"
            allocate(cached_forward_babushkin_elements(matrix_element_capacity), stat=storage_status)
            if (storage_status /= 0) error stop "resize_transition_matrix_arrays: cannot allocate cached_forward_babushkin_elements"
            allocate(cached_reverse_babushkin_elements(matrix_element_capacity), stat=storage_status)
            if (storage_status /= 0) error stop "resize_transition_matrix_arrays: cannot allocate cached_reverse_babushkin_elements"
            allocate(cached_forward_coulomb_elements(matrix_element_capacity), stat=storage_status)
            if (storage_status /= 0) error stop "resize_transition_matrix_arrays: cannot allocate cached_forward_coulomb_elements"
            allocate(cached_reverse_coulomb_elements(matrix_element_capacity), stat=storage_status)
            if (storage_status /= 0) error stop "resize_transition_matrix_arrays: cannot allocate cached_reverse_coulomb_elements"
            allocate(cached_forward_magnetic_elements(matrix_element_capacity), stat=storage_status)
            if (storage_status /= 0) error stop "resize_transition_matrix_arrays: cannot allocate cached_forward_magnetic_elements"
            allocate(cached_reverse_magnetic_elements(matrix_element_capacity), stat=storage_status)
            if (storage_status /= 0) error stop "resize_transition_matrix_arrays: cannot allocate cached_reverse_magnetic_elements"
            allocate(lab(matrix_element_capacity), stat=storage_status)
            if (storage_status /= 0) error stop "resize_transition_matrix_arrays: cannot allocate lab"
            allocate(nptr(matrix_element_capacity), stat=storage_status)
            if (storage_status /= 0) error stop "resize_transition_matrix_arrays: cannot allocate nptr"
        case (2)
            new_capacity = 2*matrix_element_capacity
            used = matrix_element_capacity
            if (present(populated)) used = populated
            allocate(resized_lab(new_capacity))
            resized_lab(:used) = lab(:used)
            call move_alloc(resized_lab, lab)
            allocate(resized_nptr(new_capacity))
            resized_nptr(:used) = nptr(:used)
            call move_alloc(resized_nptr, nptr)
            ! These work arrays are filled after storage for the incoming block is ready.
            deallocate(cached_first_orbital_indices)
            allocate(cached_first_orbital_indices(new_capacity))
            deallocate(cached_second_orbital_indices)
            allocate(cached_second_orbital_indices(new_capacity))
            deallocate(cached_forward_babushkin_elements)
            allocate(cached_forward_babushkin_elements(new_capacity))
            deallocate(cached_reverse_babushkin_elements)
            allocate(cached_reverse_babushkin_elements(new_capacity))
            deallocate(cached_forward_coulomb_elements)
            allocate(cached_forward_coulomb_elements(new_capacity))
            deallocate(cached_reverse_coulomb_elements)
            allocate(cached_reverse_coulomb_elements(new_capacity))
            deallocate(cached_forward_magnetic_elements)
            allocate(cached_forward_magnetic_elements(new_capacity))
            deallocate(cached_reverse_magnetic_elements)
            allocate(cached_reverse_magnetic_elements(new_capacity))
            matrix_element_capacity = new_capacity
        case (3)
            if (allocated(cached_first_orbital_indices)) then
                deallocate(cached_first_orbital_indices)
            else
                write(error_unit,'(a)') "resize_transition_matrix_arrays: cached_first_orbital_indices is not allocated"
            end if
            if (allocated(cached_second_orbital_indices)) then
                deallocate(cached_second_orbital_indices)
            else
                write(error_unit,'(a)') "resize_transition_matrix_arrays: cached_second_orbital_indices is not allocated"
            end if
            if (allocated(cached_forward_babushkin_elements)) then
                deallocate(cached_forward_babushkin_elements)
            else
                write(error_unit,'(a)') "resize_transition_matrix_arrays: cached_forward_babushkin_elements is not allocated"
            end if
            if (allocated(cached_reverse_babushkin_elements)) then
                deallocate(cached_reverse_babushkin_elements)
            else
                write(error_unit,'(a)') "resize_transition_matrix_arrays: cached_reverse_babushkin_elements is not allocated"
            end if
            if (allocated(cached_forward_coulomb_elements)) then
                deallocate(cached_forward_coulomb_elements)
            else
                write(error_unit,'(a)') "resize_transition_matrix_arrays: cached_forward_coulomb_elements is not allocated"
            end if
            if (allocated(cached_reverse_coulomb_elements)) then
                deallocate(cached_reverse_coulomb_elements)
            else
                write(error_unit,'(a)') "resize_transition_matrix_arrays: cached_reverse_coulomb_elements is not allocated"
            end if
            if (allocated(cached_forward_magnetic_elements)) then
                deallocate(cached_forward_magnetic_elements)
            else
                write(error_unit,'(a)') "resize_transition_matrix_arrays: cached_forward_magnetic_elements is not allocated"
            end if
            if (allocated(cached_reverse_magnetic_elements)) then
                deallocate(cached_reverse_magnetic_elements)
            else
                write(error_unit,'(a)') "resize_transition_matrix_arrays: cached_reverse_magnetic_elements is not allocated"
            end if
            if (allocated(lab)) then
                deallocate(lab)
            else
                write(error_unit,'(a)') "resize_transition_matrix_arrays: lab is not allocated"
            end if
            if (allocated(nptr)) then
                deallocate(nptr)
            else
                write(error_unit,'(a)') "resize_transition_matrix_arrays: nptr is not allocated"
            end if
        case default
            write (error_unit, *) "resize_transition_matrix_arrays: Invalid resize_mode = ", resize_mode
            stop
        end select
        return
    end subroutine resize_transition_matrix_arrays
end module resize_transition_matrix_arrays_interface
