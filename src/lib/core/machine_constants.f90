! Set machine precision and exponential limits from LAPACK's floating-point queries.
module machine_constants
    implicit none (type, external)

    ! Module interface
    private
    public :: initialize_machine_constants
contains
    subroutine initialize_machine_constants
        ! Module dependencies
        use debug_output_settings, only: angular_debug_unit, ensure_debug_output
        use, intrinsic :: iso_fortran_env, only: real64
        use debug_output_settings, only: general_debug_flags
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
        if (general_debug_flags(1)) then
            call ensure_debug_output()
            write (angular_debug_unit, '(/,A)') "Floating-point limits from LAPACK"
            write (angular_debug_unit, '(A,F8.0)') "maximum_decimal_exponent (machine-base exponent limit) = ", &
                maximum_decimal_exponent
            write (angular_debug_unit, '(A,ES20.12E3)') "maximum_exp_argument = ", maximum_exp_argument, &
                "minimum_exp_argument = ", minimum_exp_argument, "machine_precision = ", machine_precision
        end if
        return
        return
    end subroutine initialize_machine_constants
end module machine_constants
