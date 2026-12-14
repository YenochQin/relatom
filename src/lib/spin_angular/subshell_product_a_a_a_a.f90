! Multiply four single-tensor elements on distinct subshells.
module subshell_product_a_a_a_a
    implicit none (type, external)

    ! Module interface
    private
    public :: evaluate_subshell_product_a_a_a_a
contains
    subroutine evaluate_subshell_product_a_a_a_a(bra_shell_codes_1,bra_shell_codes_2,bra_shell_codes_3,bra_shell_codes_4, &
        & bra_shell_values_1, &
        bra_shell_values_2,bra_shell_values_3,bra_shell_values_4,ket_shell_codes_1,ket_shell_codes_2,  &
        ket_shell_codes_3,ket_shell_codes_4,ket_shell_values_1,ket_shell_values_2,ket_shell_values_3, &
        ket_shell_values_4,q_projection_1,q_projection_2,q_projection_3,q_projection_4,subshell_matrix_element)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use numeric_constants,          only: zero, tenth, angular_tolerance
        use subshell_tensor_diagnostics, only: report_subshell_tensor_error
        use quasispin_cg_rank_half, only: evaluate_quasispin_cg_rank_half
        use jj_reduced_cfp, only: evaluate_jj_reduced_cfp
        implicit none (type, external)

        ! Arguments
        integer,      intent(in) :: bra_shell_codes_1(7),bra_shell_codes_2(7),bra_shell_codes_3(7), &
            bra_shell_codes_4(7),ket_shell_codes_1(7),ket_shell_codes_2(7),ket_shell_codes_3(7),ket_shell_codes_4(7)
        real(real64), intent(in)               :: q_projection_1,q_projection_2,q_projection_3,q_projection_4
        real(real64), intent(in) :: bra_shell_values_1(3),bra_shell_values_2(3),bra_shell_values_3(3), &
            bra_shell_values_4(3),ket_shell_values_1(3),ket_shell_values_2(3),ket_shell_values_3(3), &
            ket_shell_values_4(3)
        real(real64), intent(out)              :: subshell_matrix_element

        ! Local declarations
        integer :: occupation_change_1, occupation_change_2, occupation_change_3, occupation_change_4
        real(real64) :: cg_product, second_reduced_cfp, next_cg_factor, first_reduced_cfp, third_reduced_cfp, &
            fourth_reduced_cfp
        subshell_matrix_element=zero
        if(bra_shell_codes_1(3) > 9) then
            if(bra_shell_codes_1(4) > 2) call report_subshell_tensor_error(30)
            if(ket_shell_codes_1(4) > 2) call report_subshell_tensor_error(30)
        end if
        if(bra_shell_codes_2(3) > 9) then
            if(bra_shell_codes_2(4) > 2) call report_subshell_tensor_error(30)
            if(ket_shell_codes_2(4) > 2) call report_subshell_tensor_error(30)
        end if
        if(bra_shell_codes_3(3) > 9) then
            if(bra_shell_codes_3(4) > 2) call report_subshell_tensor_error(30)
            if(ket_shell_codes_3(4) > 2) call report_subshell_tensor_error(30)
        end if
        if(bra_shell_codes_4(3) > 9) then
            if(bra_shell_codes_4(4) > 2) call report_subshell_tensor_error(30)
            if(ket_shell_codes_4(4) > 2) call report_subshell_tensor_error(30)
        end if
        occupation_change_1=q_projection_1+q_projection_1+tenth*q_projection_1
        if(bra_shell_codes_1(4) /= (ket_shell_codes_1(4)+occupation_change_1))return
        occupation_change_2=q_projection_2+q_projection_2+tenth*q_projection_2
        if(bra_shell_codes_2(4) /= (ket_shell_codes_2(4)+occupation_change_2))return
        occupation_change_3=q_projection_3+q_projection_3+tenth*q_projection_3
        if(bra_shell_codes_3(4) /= (ket_shell_codes_3(4)+occupation_change_3))return
        occupation_change_4=q_projection_4+q_projection_4+tenth*q_projection_4
        if(bra_shell_codes_4(4) /= (ket_shell_codes_4(4)+occupation_change_4))return
        call evaluate_quasispin_cg_rank_half(ket_shell_values_1(1),ket_shell_values_1(3),q_projection_1,bra_shell_values_1(1), &
            bra_shell_values_1(3),cg_product)
        if(abs(cg_product) < angular_tolerance)return
        call evaluate_quasispin_cg_rank_half(ket_shell_values_2(1),ket_shell_values_2(3),q_projection_2,bra_shell_values_2(1), &
            bra_shell_values_2(3),next_cg_factor)
        if(abs(next_cg_factor) < angular_tolerance)return
        cg_product=cg_product*next_cg_factor
        call evaluate_quasispin_cg_rank_half(ket_shell_values_3(1),ket_shell_values_3(3),q_projection_3,bra_shell_values_3(1), &
            bra_shell_values_3(3),next_cg_factor)
        if(abs(next_cg_factor) < angular_tolerance)return
        cg_product=cg_product*next_cg_factor
        call evaluate_quasispin_cg_rank_half(ket_shell_values_4(1),ket_shell_values_4(3),q_projection_4,bra_shell_values_4(1), &
            bra_shell_values_4(3),next_cg_factor)
        if(abs(next_cg_factor) < angular_tolerance)return
        cg_product=cg_product*next_cg_factor
        call evaluate_jj_reduced_cfp(bra_shell_codes_1(3),bra_shell_codes_1(1),bra_shell_codes_1(7),bra_shell_codes_1(6), &
            ket_shell_codes_1(1),ket_shell_codes_1(7),ket_shell_codes_1(6),first_reduced_cfp)
        if(abs(first_reduced_cfp) < angular_tolerance)return
        call evaluate_jj_reduced_cfp(bra_shell_codes_2(3),bra_shell_codes_2(1),bra_shell_codes_2(7),bra_shell_codes_2(6), &
            ket_shell_codes_2(1),ket_shell_codes_2(7),ket_shell_codes_2(6),second_reduced_cfp)
        if(abs(second_reduced_cfp) < angular_tolerance)return
        call evaluate_jj_reduced_cfp(bra_shell_codes_3(3),bra_shell_codes_3(1),bra_shell_codes_3(7),bra_shell_codes_3(6), &
            ket_shell_codes_3(1),ket_shell_codes_3(7),ket_shell_codes_3(6),third_reduced_cfp)
        if(abs(third_reduced_cfp) < angular_tolerance)return
        call evaluate_jj_reduced_cfp(bra_shell_codes_4(3),bra_shell_codes_4(1),bra_shell_codes_4(7),bra_shell_codes_4(6), &
            ket_shell_codes_4(1),ket_shell_codes_4(7),ket_shell_codes_4(6),fourth_reduced_cfp)
        if(abs(fourth_reduced_cfp) < angular_tolerance)return
        subshell_matrix_element=cg_product*first_reduced_cfp*second_reduced_cfp*third_reduced_cfp*fourth_reduced_cfp/ &
            sqrt(real((bra_shell_codes_1(7)+1)*(bra_shell_codes_2(7)+1)*(bra_shell_codes_3(7)+1)* &
            (bra_shell_codes_4(7)+1), kind=real64))
        return
    end subroutine evaluate_subshell_product_a_a_a_a
end module subshell_product_a_a_a_a
