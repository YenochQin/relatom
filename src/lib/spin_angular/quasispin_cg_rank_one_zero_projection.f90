! Evaluate a rank-one quasispin coefficient with projection zero.
module quasispin_cg_rank_one_zero_projection
    implicit none (type, external)

    ! Module interface
    private
    public :: evaluate_quasispin_cg_rank_one_zero_projection
contains
    subroutine evaluate_quasispin_cg_rank_one_zero_projection(ket_q,ket_q_projection,bra_q,bra_q_projection,cg_coefficient)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use numeric_constants,          only: zero, tenth, one, two, three, quasispin_tolerance
        use angular_triangle_and_parity, only: satisfies_angular_triangle_and_parity
        implicit none (type, external)

        ! Arguments
        real(real64), intent(in)  :: ket_q, ket_q_projection, bra_q, bra_q_projection
        real(real64), intent(out) :: cg_coefficient

        ! Local declarations
        integer :: two_ket_q, two_bra_q, zero_projection_parity_sum, rank_one_coupling_case
        cg_coefficient=zero
        two_ket_q=two*ket_q+tenth
        two_bra_q=two*bra_q+tenth
        if(satisfies_angular_triangle_and_parity(two_ket_q,two_bra_q,2) == 0)return
        if(abs(ket_q_projection-bra_q_projection) > quasispin_tolerance) return
        if((ket_q+tenth) < abs(ket_q_projection)) return
        if((bra_q+tenth) < abs(bra_q_projection)) return
        if(abs(ket_q_projection) <= quasispin_tolerance) then
            zero_projection_parity_sum=ket_q+bra_q+one+tenth
            if((zero_projection_parity_sum/2)*2 /= zero_projection_parity_sum) return
        end if
        rank_one_coupling_case=ket_q-bra_q+two+tenth
        if(rank_one_coupling_case <= 0) return
        if(rank_one_coupling_case > 3) return
        if (rank_one_coupling_case == 1) then
            cg_coefficient=sqrt(((bra_q+bra_q_projection)*(bra_q-bra_q_projection))/((two*bra_q-one)*bra_q))
        else if (rank_one_coupling_case == 2) then
            cg_coefficient=bra_q_projection/sqrt(bra_q*(bra_q+one))
        else if (rank_one_coupling_case == 3) then
            cg_coefficient=-sqrt(((bra_q+bra_q_projection+one)*(bra_q-bra_q_projection+one))/((bra_q+one)*(two*bra_q+ &
                three)))
        end if
        return
    end subroutine evaluate_quasispin_cg_rank_one_zero_projection
end module quasispin_cg_rank_one_zero_projection
