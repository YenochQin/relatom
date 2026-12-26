module angular_coefficient_buffer_state
    ! Module dependencies
    use, intrinsic :: iso_fortran_env, only: real64
    implicit none (type, external)

    ! Module interface
    private :: real64

    ! Module state
    integer :: angular_buffer_capacity, angular_coefficient_count
    ! Labels occupy the first dimension. Column i belongs to angular_coefficients(i).
    integer, allocatable :: angular_coefficient_labels(:, :)
    real(real64), allocatable :: angular_coefficients(:)
end module angular_coefficient_buffer_state
