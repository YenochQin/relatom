module resize_transition_integral_arrays_interface
    use transition_matrix_workspace, only: check_transition_allocation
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
        use input_error_handling, only: fail_file_io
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
            call check_transition_allocation(storage_status)
            allocate(transition_ket_csf_indices(integral_capacity), stat=storage_status)
            call check_transition_allocation(storage_status)
            allocate(transition_angular_coefficients(integral_capacity), stat=storage_status)
            call check_transition_allocation(storage_status)
        case (2)
            if (integral_capacity < 1) &
                call fail_file_io("Grow transition angular workspace",1,"Uninitialized transition angular workspace")
            if (integral_capacity > shiftr(huge(0),1)) &
                call fail_file_io("Grow transition angular workspace",1,"Integer capacity exceeded")
            new_capacity = 2*integral_capacity
            used = integral_capacity
            if (present(populated)) used = populated
            allocate(resized_transition_bra_csf_indices(new_capacity),stat=storage_status)
            call check_transition_allocation(storage_status)
            resized_transition_bra_csf_indices(:used) = transition_bra_csf_indices(:used)
            call move_alloc(resized_transition_bra_csf_indices, transition_bra_csf_indices)
            allocate(resized_transition_ket_csf_indices(new_capacity),stat=storage_status)
            call check_transition_allocation(storage_status)
            resized_transition_ket_csf_indices(:used) = transition_ket_csf_indices(:used)
            call move_alloc(resized_transition_ket_csf_indices, transition_ket_csf_indices)
            allocate(resized_transition_angular_coefficients(new_capacity),stat=storage_status)
            call check_transition_allocation(storage_status)
            resized_transition_angular_coefficients(:used) = transition_angular_coefficients(:used)
            call move_alloc(resized_transition_angular_coefficients, transition_angular_coefficients)
            integral_capacity = new_capacity
        case (3)
            integral_capacity = 0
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
            call fail_file_io("Resize transition arrays",1,"Invalid resize mode")
        end select
        return
    end subroutine resize_transition_integral_arrays
end module resize_transition_integral_arrays_interface
