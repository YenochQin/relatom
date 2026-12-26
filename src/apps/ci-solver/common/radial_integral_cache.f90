module radial_integral_cache
    use, intrinsic :: iso_fortran_env, only: real64
    implicit none (type, external)
    private
    public :: grow_radial_integral_cache
contains
    subroutine grow_radial_integral_cache(indices, values, used, new_capacity)
        integer, allocatable, intent(inout) :: indices(:)
        real(real64), allocatable, intent(inout) :: values(:)
        integer, intent(in) :: used, new_capacity
        integer, allocatable :: new_indices(:)
        real(real64), allocatable :: new_values(:)

        allocate(new_indices(new_capacity), new_values(new_capacity))
        new_indices(:used) = indices(:used)
        new_values(:used) = values(:used)
        call move_alloc(new_indices, indices)
        call move_alloc(new_values, values)
    end subroutine grow_radial_integral_cache
end module radial_integral_cache
