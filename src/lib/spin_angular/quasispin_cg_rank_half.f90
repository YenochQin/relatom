! Evaluate a quasispin Clebsch–Gordan coefficient of rank one half.
module quasispin_cg_rank_half
    implicit none (type, external)

    ! Module interface
    private
    public :: evaluate_quasispin_cg_rank_half
contains
    subroutine evaluate_quasispin_cg_rank_half(ket_q,ket_q_projection,operator_q_projection,bra_q,bra_q_projection,cg_coefficient)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use numeric_constants,          only: zero, tenth, half, one, two, quasispin_tolerance
        use angular_triangle_and_parity, only: satisfies_angular_triangle_and_parity
        implicit none (type, external)

        ! Arguments
        real(real64), intent(in)  :: ket_q, ket_q_projection, operator_q_projection, bra_q, bra_q_projection
        real(real64), intent(out) :: cg_coefficient

        ! Local declarations
        integer                    :: two_ket_q, two_bra_q, projection_sign_index
        real(real64) :: projection_signs(2)
        projection_signs(1)=one
        projection_signs(2)=-one
        cg_coefficient=zero
        two_ket_q=two*ket_q+tenth
        two_bra_q=two*bra_q+tenth
        if(satisfies_angular_triangle_and_parity(two_ket_q,two_bra_q,1) == 0)return
        if(abs(ket_q_projection+operator_q_projection-bra_q_projection) > quasispin_tolerance)return
        if((half+tenth) < abs(operator_q_projection))return
        if((ket_q+tenth) < abs(ket_q_projection))return
        if((bra_q+tenth) < abs(bra_q_projection))return
        projection_sign_index=abs(half-operator_q_projection)+one+tenth
        if(abs(ket_q+half-bra_q) < quasispin_tolerance) then
            cg_coefficient=sqrt((bra_q+projection_signs(projection_sign_index)*bra_q_projection)/(two*bra_q))
        else
            if(abs(ket_q-half-bra_q) > quasispin_tolerance)return
            cg_coefficient=-projection_signs(projection_sign_index)*sqrt((bra_q- &
                projection_signs(projection_sign_index)*bra_q_projection+one)/(two*bra_q+two))
        end if
        return
    end subroutine evaluate_quasispin_cg_rank_half
end module quasispin_cg_rank_half
