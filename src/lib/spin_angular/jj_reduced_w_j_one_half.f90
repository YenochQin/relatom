! Look up pair-tensor elements for j = 1/2 by quasispin and angular rank.
module jj_reduced_w_j_one_half
    implicit none (type, external)

    ! Module interface
    private
    public :: evaluate_reduced_w_j_one_half
contains
    subroutine evaluate_reduced_w_j_one_half(bra_term_index,ket_term_index,quasispin_rank,angular_rank,reduced_w_element)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: error_unit
        use, intrinsic :: iso_fortran_env, only: real64
        use numeric_constants,          only: zero
        use jj_reduced_coefficients, only: first_same_parity_terms_low_j
        implicit none (type, external)

        ! Arguments
        integer,      intent(in)  :: bra_term_index, ket_term_index, quasispin_rank, angular_rank
        real(real64), intent(out) :: reduced_w_element

        ! Local declarations

        ! Initial values
        integer, parameter :: w_numerators_0_1(2) = [ &
            6, 0 ]
        integer, parameter :: w_numerators_1_0(2) = [ &
            0, 6 ]
        reduced_w_element=zero
        if(first_same_parity_terms_low_j(bra_term_index) /= first_same_parity_terms_low_j(ket_term_index)) return
        if(bra_term_index > 2) return
        if(quasispin_rank == 0 .and. angular_rank == 0) then
            reduced_w_element=-sqrt(real(2, kind=real64))
        else if(quasispin_rank == 1 .and. angular_rank == 0) then
            reduced_w_element=-sqrt(real(w_numerators_1_0(bra_term_index), kind=real64))
        else if(quasispin_rank == 0 .and. angular_rank == 1) then
            reduced_w_element=-sqrt(real(w_numerators_0_1(bra_term_index), kind=real64))
        else
            write(error_unit,"(2(A,I0))") "bra_term_index = ", bra_term_index, ", ket_term_index = ", ket_term_index
            write(error_unit,"(A)") "Unsupported term or rank in evaluate_reduced_w_j_one_half"
            stop
        end if
        return
    end subroutine evaluate_reduced_w_j_one_half
end module jj_reduced_w_j_one_half
