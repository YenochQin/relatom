! Look up low-rank pair-tensor elements for j = 7/2 and dispatch higher ranks.
module jj_reduced_w_j_seven_halves
    implicit none (type, external)

    ! Module interface
    private
    public :: evaluate_reduced_w_j_seven_halves
contains
    subroutine evaluate_reduced_w_j_seven_halves(bra_term_index,ket_term_index,quasispin_rank,angular_rank,reduced_w_element)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use numeric_constants,          only: zero
        use jj_reduced_coefficients, only: first_same_parity_terms_low_j
        use jj_reduced_w_j_seven_halves_higher_ranks, only: evaluate_reduced_w_j_seven_halves_high_rank
        implicit none (type, external)

        ! Arguments
        integer,      intent(in)  :: bra_term_index, ket_term_index, quasispin_rank, angular_rank
        real(real64), intent(out) :: reduced_w_element

        ! Local declarations

        ! Initial values
        integer, parameter :: w_numerators_0_0(14) = [ &
            32, 48, 128, 80, 96, 128, 20, 60, 20, 108, 36, 44, 156, 68 ]
        integer, parameter :: w_numerators_1_0(14) = [ &
            6, 9, 120, 15, 18, 24, 30, 30, 0, 54, 0, 0, 78, 0 ]
        integer, parameter :: w_numerators_0_1(14) = [ &
            10, 35, 168, 165, 286, 680, 0, 30, 10, 180, 60, 110, 546, 408 ]
        reduced_w_element=zero
        if(first_same_parity_terms_low_j(bra_term_index) /= first_same_parity_terms_low_j(ket_term_index)) return
        if(bra_term_index < 12 .or. bra_term_index > 25) return
        if(quasispin_rank == 0 .and. angular_rank == 0) then
            if(bra_term_index /= ket_term_index) return
            reduced_w_element=-sqrt(real(w_numerators_0_0(bra_term_index-11), kind=real64))
        else if(quasispin_rank == 1 .and. angular_rank == 0) then
            if(bra_term_index /= ket_term_index) return
            reduced_w_element=-sqrt(real(w_numerators_1_0(bra_term_index-11), kind=real64))
        else if(quasispin_rank == 0 .and. angular_rank == 1) then
            if(bra_term_index /= ket_term_index) return
            reduced_w_element=-sqrt(real(w_numerators_0_1(bra_term_index-11), kind=real64)/real(7, kind=real64))
        else
            call evaluate_reduced_w_j_seven_halves_high_rank(bra_term_index,ket_term_index,quasispin_rank,angular_rank, &
                & reduced_w_element)
        end if
        return
    end subroutine evaluate_reduced_w_j_seven_halves
end module jj_reduced_w_j_seven_halves
