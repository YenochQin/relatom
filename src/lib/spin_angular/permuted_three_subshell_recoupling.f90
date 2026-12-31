! Order three active subshells and apply the tensor permutation phase.
module permuted_three_subshell_recoupling
    implicit none (type, external)

    ! Module interface
    private
    public :: recouple_permuted_three_subshells
contains
    subroutine recouple_permuted_three_subshells(first_shell_position,second_shell_position,third_shell_position,two_rank_1, &
        & two_rank_2, &
        two_rank_3,evaluate_coefficient,coupling_allowed,recoupling_coefficient)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64, error_unit
        use three_subshell_recoupling, only: recouple_three_subshells
        implicit none (type, external)

        ! Arguments
        integer, intent(in)       :: first_shell_position,second_shell_position,third_shell_position,two_rank_1, &
            two_rank_2,two_rank_3,evaluate_coefficient
        integer, intent(out)      :: coupling_allowed
        real(real64), intent(out) :: recoupling_coefficient

        ! Local declarations
        integer :: phase_sum

        if (first_shell_position == second_shell_position) then
            write(error_unit,'(5x,"The first and second shell positions must differ in recouple_permuted_three_subshells")')
            stop
        end if

        ! Use the ordered three-shell routine and compensate for the tensor order.
        if((third_shell_position > first_shell_position).and.(third_shell_position > second_shell_position)) then
            if(first_shell_position-second_shell_position < 0) then
                call recouple_three_subshells(first_shell_position,second_shell_position,third_shell_position,two_rank_1, &
                    & two_rank_2, &
                    two_rank_3,evaluate_coefficient,coupling_allowed,recoupling_coefficient)
            else
                call recouple_three_subshells(second_shell_position,first_shell_position,third_shell_position,two_rank_2, &
                    & two_rank_1, &
                    two_rank_3,evaluate_coefficient,coupling_allowed,recoupling_coefficient)
                phase_sum=two_rank_1+two_rank_2-two_rank_3
                if((phase_sum/4)*4 /= phase_sum)recoupling_coefficient=-recoupling_coefficient
            end if
        else if((third_shell_position < first_shell_position).and.(third_shell_position < second_shell_position)) then
            if(first_shell_position-second_shell_position < 0) then
                call recouple_three_subshells(third_shell_position,first_shell_position,second_shell_position,two_rank_3, &
                    & two_rank_1, &
                    two_rank_2,evaluate_coefficient,coupling_allowed,recoupling_coefficient)
                if((two_rank_3/2)*2 /= two_rank_3)recoupling_coefficient=-recoupling_coefficient
            else
                call recouple_three_subshells(third_shell_position,second_shell_position,first_shell_position,two_rank_3, &
                    & two_rank_2, &
                    two_rank_1,evaluate_coefficient,coupling_allowed,recoupling_coefficient)
                phase_sum=two_rank_1+two_rank_2+two_rank_3
                if((phase_sum/4)*4 /= phase_sum)recoupling_coefficient=-recoupling_coefficient
            end if
        else
            if(first_shell_position-second_shell_position < 0)then
                call recouple_three_subshells(first_shell_position,third_shell_position,second_shell_position,two_rank_1, &
                    & two_rank_3, &
                    two_rank_2,evaluate_coefficient,coupling_allowed,recoupling_coefficient)
                phase_sum=two_rank_1-two_rank_2-two_rank_3
                if((phase_sum/4)*4 /= phase_sum)recoupling_coefficient=-recoupling_coefficient
            else
                call recouple_three_subshells(second_shell_position,third_shell_position,first_shell_position,two_rank_2, &
                    & two_rank_3, &
                    two_rank_1,evaluate_coefficient,coupling_allowed,recoupling_coefficient)
                if((two_rank_1/2)*2 /= two_rank_1)recoupling_coefficient=-recoupling_coefficient
            end if
        end if
        return
    end subroutine recouple_permuted_three_subshells
end module permuted_three_subshell_recoupling
