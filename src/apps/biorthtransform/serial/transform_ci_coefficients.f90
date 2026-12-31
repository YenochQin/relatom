module transform_ci_coefficients_interface
    use iso_fortran_env, only: real64
    use biorthogonal_subshell_layout, only: biorthogonal_angular_unit
    use biorthogonal_occupations, only: occupation_table, apply_occupation_factor
    use transfer_powers, only: scale_core,capacity,add_power
    use mcp_coefficient_storage, only: read_transfer_group, release_transfer_group, apply_subshell_transfer
    implicit none (type, external)
    private
    public :: transform_ci_coefficients
contains
    ! Rotate one kappa group. A zero-dimensional group still has a cache directory.
    subroutine transform_ci_coefficients(input,rows,levels,group,shells,rotation,inactive,total,power,occupations,block)
        integer, intent(in) :: rows,levels,group,shells,inactive,block
        real(real64), intent(inout) :: input(rows,levels)
        real(real64), intent(in) :: rotation(shells,shells)
        real(real64), intent(out) :: total(rows,levels),power(rows,levels)
        type(occupation_table), intent(in) :: occupations
        integer :: shell,order
        real(real64) :: inverse_factorial
        call read_transfer_group(biorthogonal_angular_unit,group)
        if (shells>0) call scale_core(group,inactive,rotation,input)
        do shell=inactive+1,shells
            call apply_occupation_factor(input,total,occupations,block,group,shell,rotation(shell,shell))
            power = total
            inverse_factorial = 1.0_real64
            do order=1,capacity(group)
                input = power
                call apply_subshell_transfer(input,shell,rotation(:,shell),power)
                call add_power(total,power,order,inverse_factorial)
            end do
            input = total
        end do
        call release_transfer_group()
    end subroutine
end module transform_ci_coefficients_interface
