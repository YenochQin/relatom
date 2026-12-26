program array_memory
    use, intrinsic :: iso_fortran_env, only: real64
    use atomic_calculation_state, only: requested_level_indices, resize_requested_levels
    use potential_coefficient_storage, only: reserve_potential_coefficients
    implicit none (type, external)
    integer, allocatable :: labels(:)
    real(real64), allocatable :: coefficients(:)
    integer :: capacity, i

    capacity = 0
    call reserve_potential_coefficients(labels, coefficients, capacity, 1)
    if (capacity /= 64) error stop "initial SCF coefficient capacity"
    labels = [(i, i=1,capacity)]
    coefficients = real(labels, real64)
    call reserve_potential_coefficients(labels, coefficients, capacity, 65)
    if (capacity /= 128) error stop "SCF coefficient growth"
    if (any(labels(:64) /= [(i, i=1,64)])) error stop "lost SCF orbital labels"
    if (any(abs(coefficients(:64)-real(labels(:64),real64)) > 0.0_real64)) error stop "lost SCF coefficients"

    allocate(requested_level_indices(2))
    requested_level_indices = [3, 7]
    call resize_requested_levels(5, 2)
    if (size(requested_level_indices) /= 5) error stop "level selection growth"
    if (any(requested_level_indices(:2) /= [3, 7])) error stop "lost selected levels"
    call resize_requested_levels(1, 1)
    if (size(requested_level_indices) /= 1 .or. requested_level_indices(1) /= 3) error stop "level selection shrink"
    call resize_requested_levels(0, 0)
    if (size(requested_level_indices) /= 0) error stop "empty level selection"
end program array_memory
