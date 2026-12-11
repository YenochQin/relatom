! Evaluate the Fullerton–Rinker L functions for the vacuum-polarization potential.
module fullerton_rinker_l_function_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: fullerton_rinker_l_function
contains

    !   This  function  evaluates the LK(X) functions using the analytic
    !   functions defined  in table 5  and equations  (20) and  (21)  of
    !   Fullerton and Rinker.
    real(real64) function fullerton_rinker_l_function (kernel_argument, kernel_order)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64, error_unit
        implicit none (type, external)

        ! Arguments
        real(real64) :: log_argument
        integer, intent(in) :: kernel_order
        real(real64), intent(in) :: kernel_argument

        ! Local declarations
        integer :: coefficient_column, term_index
        real(real64) :: polynomial_coefficients(6, 2)
        real(real64) :: linear_log_coefficients(3, 2)
        real(real64) :: quadratic_log_coefficients(2, 2)
        real(real64) :: asymptotic_constant, asymptotic_inverse_argument_coefficient, sum, argument_power, argument_squared, &
            linear_log_polynomial, quadratic_log_polynomial, negative_argument

        ! Initial values
        data polynomial_coefficients/ 2.008188_real64, -2.397605_real64, 1.046471_real64, -3.670660e-1_real64, &
            6.374000e-2_real64, -3.705800e-2_real64, 1.646407_real64, -2.092942_real64, 9.623100e-1_real64, &
            -2.549600e-1_real64, 1.644040e-1_real64, 0.0_real64/
        data linear_log_coefficients/ 7.51198e-1_real64, 1.38889e-1_real64, 2.0886e-2_real64, 1.37691e-1_real64, &
            -4.16667e-1_real64, &
            - 9.7486e-2_real64/
        data quadratic_log_coefficients/ -4.44444e-1_real64, -3.472e-3_real64, 4.44444e-1_real64, 1.7361e-2_real64/
        data asymptotic_constant, asymptotic_inverse_argument_coefficient/ 2.2_real64,  - 1.72_real64/
        if (kernel_order>=0 .and. kernel_order<=1) then
            if (kernel_argument == 0.0_real64) then
                if (kernel_order == 1) then
                    write (error_unit, '(/,"fullerton_rinker_l_function: Undefined for x = 0 and k = 1")')
                    stop
                end if
                sum = polynomial_coefficients(1,1)
            else if (kernel_argument <= 2.0_real64) then
                ! Use rational approximation for X < 2
                coefficient_column = kernel_order + 1
                sum = 0.0_real64
                argument_power = 1.0_real64
                do term_index = 1, 6
                    sum = sum + argument_power*polynomial_coefficients(term_index,coefficient_column)
                    argument_power = argument_power*kernel_argument
                end do
                argument_squared = kernel_argument*kernel_argument
                linear_log_polynomial = linear_log_coefficients(1,coefficient_column) + argument_squared* &
                    (linear_log_coefficients(2,coefficient_column)+argument_squared*linear_log_coefficients(3,coefficient_column))
                quadratic_log_polynomial = quadratic_log_coefficients(1,coefficient_column) + argument_squared* &
                    argument_squared*quadratic_log_coefficients(2,coefficient_column)
                log_argument = log(kernel_argument)
                linear_log_polynomial = log_argument*(linear_log_polynomial + log_argument*quadratic_log_polynomial)
                if (kernel_order /= 0) then
                    sum = sum + linear_log_polynomial
                else
                    sum = sum + kernel_argument*linear_log_polynomial
                end if
            else
                sum = asymptotic_constant + asymptotic_inverse_argument_coefficient/kernel_argument
                if (kernel_order /= 0) sum = sum + (sum + asymptotic_inverse_argument_coefficient/kernel_argument)/kernel_argument
                sum = sum/kernel_argument
                negative_argument = -kernel_argument
                sum = sum*exp(negative_argument)
            end if
            fullerton_rinker_l_function = sum
            return
        end if
        write (error_unit, '(/,"fullerton_rinker_l_function: K must be either 0 or 1")')
        stop
        return
    end function fullerton_rinker_l_function
end module fullerton_rinker_l_function_interface
