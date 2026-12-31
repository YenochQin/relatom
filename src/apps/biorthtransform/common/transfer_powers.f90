module transfer_powers
    use iso_fortran_env, only: real64
    use biorthogonal_subshell_layout, only: kappa_by_group
    implicit none (type, external)
    private
    public :: capacity, scale_core, add_power
contains
    ! All orbitals of a kappa group have the same capacity. A group
    ! consisting only of inactive orbitals has no first active shell.
    integer function capacity(group)
        integer, intent(in) :: group
        capacity = 2*abs(kappa_by_group(group))
    end function

    subroutine scale_core(group,inactive,rotation,vectors)
        integer, intent(in) :: group,inactive
        real(real64), intent(in) :: rotation(:,:)
        real(real64), intent(inout) :: vectors(:,:)
        integer :: i,subshell_capacity
        real(real64) :: inactive_shell_factor
        ! Each inactive subshell is filled to its capacity of 2*j + 1 electrons.
        if (inactive /= 0) then
            inactive_shell_factor = 1.0_real64
            do i = 1, inactive
                inactive_shell_factor = inactive_shell_factor*rotation(i,i)
            end do
            subshell_capacity = capacity(group)
            inactive_shell_factor = inactive_shell_factor**subshell_capacity
            vectors = vectors*inactive_shell_factor
        end if
    end subroutine

    subroutine add_power(total,power,order,inverse_factorial)
        real(real64), intent(inout) :: total(:,:), inverse_factorial
        real(real64), intent(in) :: power(:,:)
        integer, intent(in) :: order
        inverse_factorial = inverse_factorial/real(order,real64)
        total = total + inverse_factorial*power
    end subroutine
end module transfer_powers
