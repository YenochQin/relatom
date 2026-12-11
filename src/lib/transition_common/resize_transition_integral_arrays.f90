module resize_transition_integral_arrays_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: resize_transition_integral_arrays
contains

    ! Resize the parallel arrays of block-relative bra and ket CSF indices and their angular coefficients.
    ! resize_mode 1 allocates, 2 doubles capacity while preserving values, and 3 deallocates.
    subroutine resize_transition_integral_arrays(transition_bra_csf_indices, transition_ket_csf_indices, &
        & transition_angular_coefficients, &
        & integral_capacity, resize_mode, populated)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: error_unit
        use, intrinsic :: iso_fortran_env, only: real64
        implicit none (type, external)

        ! Arguments
        integer, intent(inout) :: integral_capacity
        integer, intent(in) :: resize_mode
        integer, allocatable :: transition_bra_csf_indices(:), transition_ket_csf_indices(:)
        real(real64), allocatable :: transition_angular_coefficients(:)

        integer, optional, intent(in) :: populated

        ! Local declarations
        integer :: storage_status
        integer :: new_capacity
        integer :: used
        integer, allocatable :: resized_transition_bra_csf_indices(:)
        integer, allocatable :: resized_transition_ket_csf_indices(:)
        real(real64), allocatable :: resized_transition_angular_coefficients(:)

        select case (resize_mode)
        case (1)
            integral_capacity = 1
            allocate(transition_bra_csf_indices(integral_capacity), stat=storage_status)
            if (storage_status /= 0) error stop "resize_transition_integral_arrays: cannot allocate transition_bra_csf_indices"
            allocate(transition_ket_csf_indices(integral_capacity), stat=storage_status)
            if (storage_status /= 0) error stop "resize_transition_integral_arrays: cannot allocate transition_ket_csf_indices"
            allocate(transition_angular_coefficients(integral_capacity), stat=storage_status)
            if (storage_status /= 0) error stop "resize_transition_integral_arrays: cannot allocate transition_angular_coefficients"
        case (2)
            new_capacity = 2*integral_capacity
            used = integral_capacity
            if (present(populated)) used = populated
            allocate(resized_transition_bra_csf_indices(new_capacity))
            resized_transition_bra_csf_indices(:used) = transition_bra_csf_indices(:used)
            call move_alloc(resized_transition_bra_csf_indices, transition_bra_csf_indices)
            allocate(resized_transition_ket_csf_indices(new_capacity))
            resized_transition_ket_csf_indices(:used) = transition_ket_csf_indices(:used)
            call move_alloc(resized_transition_ket_csf_indices, transition_ket_csf_indices)
            allocate(resized_transition_angular_coefficients(new_capacity))
            resized_transition_angular_coefficients(:used) = transition_angular_coefficients(:used)
            call move_alloc(resized_transition_angular_coefficients, transition_angular_coefficients)
            integral_capacity = new_capacity
        case (3)
            if (allocated(transition_bra_csf_indices)) then
                deallocate(transition_bra_csf_indices)
            else
                write(error_unit,'(a)') "resize_transition_integral_arrays: transition_bra_csf_indices is not allocated"
            end if
            if (allocated(transition_ket_csf_indices)) then
                deallocate(transition_ket_csf_indices)
            else
                write(error_unit,'(a)') "resize_transition_integral_arrays: transition_ket_csf_indices is not allocated"
            end if
            if (allocated(transition_angular_coefficients)) then
                deallocate(transition_angular_coefficients)
            else
                write(error_unit,'(a)') "resize_transition_integral_arrays: transition_angular_coefficients is not allocated"
            end if
        case default
            write (error_unit, *) "resize_transition_integral_arrays: Invalid resize_mode = ", resize_mode
            stop
        end select
        return
    end subroutine resize_transition_integral_arrays
end module resize_transition_integral_arrays_interface
