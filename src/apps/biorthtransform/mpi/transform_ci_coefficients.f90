module transform_ci_coefficients_interface
    use iso_fortran_env, only: real64
    use biorthogonal_subshell_layout, only: biorthogonal_angular_unit
    use biorthogonal_occupations, only: occupation_table, apply_occupation_factor
    use transfer_powers, only: scale_core,capacity,add_power
    use mcp_coefficient_storage, only: read_transfer_group, release_transfer_group, apply_subshell_transfer
    use mpi_f08, only: mpi_count_kind, mpi_allreduce, mpi_double_precision, mpi_sum, mpi_comm_world
    use mpi_element_counts, only: checked_mpi_count
    use mpi_io_errors, only: check_mpi_status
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
        integer :: count,status
        real(real64) :: local(rows,levels)

        count = checked_mpi_count(size(input,kind=mpi_count_kind),"transform_ci_coefficients")
        call read_transfer_group(biorthogonal_angular_unit,group)
        if (shells>0) call scale_core(group,inactive,rotation,input)
        do shell=inactive+1,shells
            call apply_occupation_factor(input,local,occupations,block,group,shell,rotation(shell,shell))
            call mpi_allreduce(local,total,count,mpi_double_precision,mpi_sum,mpi_comm_world,status)
            call check_mpi_status(status,"Biorthogonal transfer reduction")
            power = total
            inverse_factorial = 1.0_real64
            do order=1,capacity(group)
                input = power
                call apply_subshell_transfer(input,shell,rotation(:,shell),local)
                call mpi_allreduce(local,power,count,mpi_double_precision,mpi_sum,mpi_comm_world,status)
                call check_mpi_status(status,"Biorthogonal transfer reduction")
                call add_power(total,power,order,inverse_factorial)
            end do
            input = total
        end do
        call release_transfer_group()
    end subroutine
end module transform_ci_coefficients_interface
