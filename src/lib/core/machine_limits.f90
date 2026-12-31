! Set machine precision and exponential limits from LAPACK's floating-point queries.
module machine_limits
    implicit none (type, external)

    ! Module interface
    private
    public :: set_machine_limits
contains
    subroutine set_machine_limits
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use atomic_calculation_state, only: maximum_exp_argument, minimum_exp_argument, machine_precision, maximum_decimal_exponent
        use blas_lapack_interfaces, only: dlamch
        implicit none (type, external)

        ! Local declarations
        real(real64) :: machine_limit
        maximum_decimal_exponent = dlamch("L")
        machine_limit = dlamch("O")
        maximum_exp_argument = log(machine_limit)
        machine_limit = dlamch("U")
        minimum_exp_argument = log(machine_limit)
        machine_precision = dlamch("E")
    end subroutine set_machine_limits
end module machine_limits
