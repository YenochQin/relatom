module potential_coefficient_storage
    use iso_fortran_env, only: real64
    implicit none (type, external)
    private
    public :: reserve_potential_coefficients
contains
    subroutine reserve_potential_coefficients(labels, coefficients, capacity, required)
        integer, allocatable, intent(inout) :: labels(:)
        real(real64), allocatable, intent(inout) :: coefficients(:)
        integer, intent(inout) :: capacity
        integer, intent(in) :: required
        integer :: new_capacity
        integer, allocatable :: new_labels(:)
        real(real64), allocatable :: new_coefficients(:)

        if (required <= capacity) return
        if (capacity > huge(capacity)-capacity) error stop "SCF coefficient capacity overflow"
        new_capacity = max(64, 2*capacity, required)
        allocate(new_labels(new_capacity), new_coefficients(new_capacity))
        ! A request comes when the next coefficient would exceed the current table.
        if (capacity > 0) then
            new_labels(:capacity) = labels(:capacity)
            new_coefficients(:capacity) = coefficients(:capacity)
        end if
        call move_alloc(new_labels, labels)
        call move_alloc(new_coefficients, coefficients)
        capacity = new_capacity
    end subroutine reserve_potential_coefficients
end module potential_coefficient_storage
