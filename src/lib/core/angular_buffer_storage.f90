! Allocation and transfer of the six integer labels and the real coefficient.
module angular_buffer_storage
    use iso_fortran_env, only: real64, error_unit
    use angular_coefficient_buffer_state, only: angular_coefficient_labels, angular_coefficients, angular_buffer_capacity
    implicit none (type, external)
    private
    integer, parameter, public :: initial_capacity = 10
    type, public :: buffer_replacement
        integer, allocatable :: labels(:,:)
        real(real64), allocatable :: values(:)
    end type
    public :: create_buffer, free_buffer, allocate_replacement, copy_terms, install_replacement, retained_size
contains
    subroutine create_buffer(status)
        integer, intent(out) :: status
        angular_buffer_capacity = initial_capacity
        allocate(angular_coefficient_labels(6,angular_buffer_capacity),stat=status)
        if (status /= 0) return
        allocate(angular_coefficients(angular_buffer_capacity),stat=status)
        if (status /= 0) deallocate(angular_coefficient_labels)
    end subroutine

    integer function retained_size(retained_terms) result(used)
        integer, optional, intent(in) :: retained_terms
        used = angular_buffer_capacity
        if (present(retained_terms)) used = retained_terms
        if (used < 0 .or. used > angular_buffer_capacity) error stop "Invalid angular buffer prefix"
        if (angular_buffer_capacity > huge(0)-angular_buffer_capacity) error stop "Angular buffer size overflow"
    end function

    subroutine allocate_replacement(next,status)
        type(buffer_replacement), intent(out) :: next
        integer, intent(out) :: status
        integer :: capacity
        capacity = 2*angular_buffer_capacity
        allocate(next%labels(6,capacity),next%values(capacity),stat=status)
    end subroutine

    subroutine copy_terms(next,used)
        type(buffer_replacement), intent(inout) :: next
        integer, intent(in) :: used
        next%labels(:,:used) = angular_coefficient_labels(:,:used)
        next%values(:used) = angular_coefficients(:used)
    end subroutine

    subroutine install_replacement(next)
        type(buffer_replacement), intent(inout) :: next
        call move_alloc(next%labels,angular_coefficient_labels)
        call move_alloc(next%values,angular_coefficients)
        angular_buffer_capacity = size(angular_coefficients)
    end subroutine

    subroutine free_buffer()
        if (allocated(angular_coefficient_labels)) then
            deallocate(angular_coefficient_labels)
        else
            write(error_unit,'(a)') "Angular coefficient labels are not allocated"
        end if
        if (allocated(angular_coefficients)) then
            deallocate(angular_coefficients)
        else
            write(error_unit,'(a)') "Angular coefficients are not allocated"
        end if
    end subroutine
end module angular_buffer_storage
