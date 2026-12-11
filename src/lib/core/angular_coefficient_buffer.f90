! Allocate, grow, or release the shared buffer for angular coefficient values and labels.
module angular_coefficient_buffer
    implicit none (type, external)

    ! Module interface
    private
    public :: manage_angular_coefficient_buffer
contains
    subroutine manage_angular_coefficient_buffer(buffer_operation, retained_terms)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64, error_unit

        use angular_coefficient_buffer_state,       only: angular_coefficient_labels, angular_coefficients, angular_buffer_capacity
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: buffer_operation
        integer, optional, intent(in) :: retained_terms

        ! Local declarations
        integer :: storage_status
        integer :: new_buffer_capacity, used
        integer, allocatable :: new_labels(:,:)
        real(real64), allocatable :: new_coefficients(:)
        select case (buffer_operation)
        case (1)
            angular_buffer_capacity = 10
            allocate(angular_coefficient_labels(6, angular_buffer_capacity), stat=storage_status)
            if (storage_status /= 0) error stop "manage_angular_coefficient_buffer: cannot allocate angular_coefficient_labels"
            allocate(angular_coefficients(angular_buffer_capacity), stat=storage_status)
            if (storage_status /= 0) error stop "manage_angular_coefficient_buffer: cannot allocate angular_coefficients"
        case (2)
            new_buffer_capacity = angular_buffer_capacity + angular_buffer_capacity
            used = angular_buffer_capacity
            if (present(retained_terms)) used = retained_terms
            allocate(new_labels(6,new_buffer_capacity), new_coefficients(new_buffer_capacity))
            new_labels(:, :used) = angular_coefficient_labels(:, :used)
            new_coefficients(:used) = angular_coefficients(:used)
            call move_alloc(new_labels, angular_coefficient_labels)
            call move_alloc(new_coefficients, angular_coefficients)
            angular_buffer_capacity = new_buffer_capacity
        case (3)
            if (allocated(angular_coefficient_labels)) then
                deallocate(angular_coefficient_labels)
            else
                write(error_unit,'(a)') "manage_angular_coefficient_buffer: angular_coefficient_labels is not allocated"
            end if
            if (allocated(angular_coefficients)) then
                deallocate(angular_coefficients)
            else
                write(error_unit,'(a)') "manage_angular_coefficient_buffer: angular_coefficients is not allocated"
            end if
        case default
            write (error_unit, *) "manage_angular_coefficient_buffer: Invalid buffer_operation = ", buffer_operation
            stop
        end select
        return
    end subroutine manage_angular_coefficient_buffer
end module angular_coefficient_buffer
