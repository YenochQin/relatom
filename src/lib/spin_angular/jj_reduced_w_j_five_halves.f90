! Look up pair-tensor elements for j = 5/2 by quasispin and angular rank.
module jj_reduced_w_j_five_halves
    implicit none (type, external)

    ! Module interface
    private
    public :: evaluate_reduced_w_j_five_halves
contains
    subroutine evaluate_reduced_w_j_five_halves(bra_term_index,ket_term_index,quasispin_rank,angular_rank,reduced_w_element)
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
        integer                 :: bra_table_index, ket_table_index

        ! Initial values
        integer, parameter :: w_numerators_0_0(6) = [ &
            54, 12, 30, 12, 30, 54 ]
        integer, parameter :: w_numerators_0_1(6) = [ &
            126, 12, 198, 0, 48, 288 ]
        integer, parameter :: w_numerators_1_2_group_1(3, 3) = reshape([ &
            420, 360, 270, 360, 0, 0, -270, 0, 0 ], [3, 3])
        integer, parameter :: w_numerators_1_2_group_2(3, 3) = reshape([ &
            0, 1960, 0, -1960, -1000, 2430, 0, 2430, 1980 ], [3, 3])
        integer, parameter :: w_numerators_0_3_group_1(3, 3) = reshape([ &
            -882, 0, 0, 0, 384, -400, 0, 400, 286 ], [3, 3])
        integer, parameter :: w_numerators_0_3_group_2(3, 3) = reshape([ &
            0, 0, 0, 0, 162, -300, 0, -300, 22 ], [3, 3])
        integer, parameter :: w_numerators_1_4_group_1(3, 3) = reshape([ &
            3780, -720, -4950, -720, 0, 0, 4950, 0, 0 ], [3, 3])
        integer, parameter :: w_numerators_1_4_group_2(3,  3) = reshape([ &
            0, 0, 3528, 0, 2430, 1980, -3528, 1980, -7722 ], [3,  3])
        integer, parameter :: w_numerators_0_5_group_1(3, 3) = reshape([ &
            -1386, 0, 0, 0, 0, -440, 0, 440, -1430 ], [3, 3])
        integer, parameter :: w_numerators_0_5_group_2(3, 3) = reshape([ &
            0, 0, 0, 0, 0, 330, 0, 330, 572 ], [3, 3])
        reduced_w_element=zero
        if(first_same_parity_terms_low_j(bra_term_index) /= first_same_parity_terms_low_j(ket_term_index)) return
        if(bra_term_index < 6 .or. bra_term_index > 11) return
        if(quasispin_rank == 0 .and. angular_rank == 0) then
            if(bra_term_index /= ket_term_index) return
            reduced_w_element=-sqrt(real(w_numerators_0_0(bra_term_index-5), kind=real64))
        else if(quasispin_rank == 1 .and. angular_rank == 0) then
            if(bra_term_index /= ket_term_index) return
            if(bra_term_index == 6) then
                reduced_w_element=-sqrt(real(48, kind=real64))
            else if(bra_term_index == 9) then
                reduced_w_element=-sqrt(real(20, kind=real64))
            else if(bra_term_index == 10) then
                reduced_w_element=-sqrt(real(10, kind=real64))
            else if(bra_term_index == 11) then
                reduced_w_element=-sqrt(real(18, kind=real64))
            end if
        else if(quasispin_rank == 0 .and. angular_rank == 1) then
            if(bra_term_index /= ket_term_index) return
            reduced_w_element=-sqrt(real(w_numerators_0_1(bra_term_index-5), kind=real64)/real(7, kind=real64))
        else if(quasispin_rank == 1 .and. angular_rank == 2) then
            if(bra_term_index < 9) then
                bra_table_index=bra_term_index-5
                ket_table_index=ket_term_index-5
                if(w_numerators_1_2_group_1(bra_table_index,ket_table_index) >= 0) then
                    reduced_w_element=sqrt(real(w_numerators_1_2_group_1(bra_table_index,ket_table_index), kind=real64)/real(7, &
                        kind=real64))
                else
                    reduced_w_element=-sqrt(-real(w_numerators_1_2_group_1(bra_table_index,ket_table_index), kind=real64)/real(7, &
                        kind=real64))
                end if
            else
                bra_table_index=bra_term_index-8
                ket_table_index=ket_term_index-8
                if(w_numerators_1_2_group_2(bra_table_index,ket_table_index) >= 0) then
                    reduced_w_element=sqrt(real(w_numerators_1_2_group_2(bra_table_index,ket_table_index), kind=real64)/real(49, &
                        kind=real64))
                else
                    reduced_w_element=-sqrt(-real(w_numerators_1_2_group_2(bra_table_index,ket_table_index), kind=real64)/real(49, &
                        kind=real64))
                end if
            end if
        else if(quasispin_rank == 0 .and. angular_rank == 3) then
            if(bra_term_index < 9) then
                bra_table_index=bra_term_index-5
                ket_table_index=ket_term_index-5
                if(w_numerators_0_3_group_1(bra_table_index,ket_table_index) >= 0) then
                    reduced_w_element=sqrt(real(w_numerators_0_3_group_1(bra_table_index,ket_table_index), kind=real64)/real(21, &
                        kind=real64))
                else
                    reduced_w_element=-sqrt(-real(w_numerators_0_3_group_1(bra_table_index,ket_table_index), kind=real64)/real(21, &
                        kind=real64))
                end if
            else
                bra_table_index=bra_term_index-8
                ket_table_index=ket_term_index-8
                if(w_numerators_0_3_group_2(bra_table_index,ket_table_index) >= 0) then
                    reduced_w_element=sqrt(real(w_numerators_0_3_group_2(bra_table_index,ket_table_index), kind=real64)/real(7, &
                        kind=real64))
                else
                    reduced_w_element=-sqrt(-real(w_numerators_0_3_group_2(bra_table_index,ket_table_index), kind=real64)/real(7, &
                        kind=real64))
                end if
            end if
        else if(quasispin_rank == 1 .and. angular_rank == 4) then
            if(bra_term_index < 9) then
                bra_table_index=bra_term_index-5
                ket_table_index=ket_term_index-5
                if(w_numerators_1_4_group_1(bra_table_index,ket_table_index) >= 0) then
                    reduced_w_element=sqrt(real(w_numerators_1_4_group_1(bra_table_index,ket_table_index), kind=real64)/real(35, &
                        kind=real64))
                else
                    reduced_w_element=-sqrt(-real(w_numerators_1_4_group_1(bra_table_index,ket_table_index), kind=real64)/real(35, &
                        kind=real64))
                end if
            else
                bra_table_index=bra_term_index-8
                ket_table_index=ket_term_index-8
                if(w_numerators_1_4_group_2(bra_table_index,ket_table_index) >= 0) then
                    reduced_w_element=sqrt(real(w_numerators_1_4_group_2(bra_table_index,ket_table_index), kind=real64)/real(49, &
                        kind=real64))
                else
                    reduced_w_element=-sqrt(-real(w_numerators_1_4_group_2(bra_table_index,ket_table_index), kind=real64)/real(49, &
                        kind=real64))
                end if
            end if
        else if(quasispin_rank == 0 .and. angular_rank == 5) then
            if(bra_term_index < 9) then
                bra_table_index=bra_term_index-5
                ket_table_index=ket_term_index-5
                if(w_numerators_0_5_group_1(bra_table_index,ket_table_index) >= 0) then
                    reduced_w_element=sqrt(real(w_numerators_0_5_group_1(bra_table_index,ket_table_index), kind=real64)/real(21, &
                        kind=real64))
                else
                    reduced_w_element=-sqrt(-real(w_numerators_0_5_group_1(bra_table_index,ket_table_index), kind=real64)/real(21, &
                        kind=real64))
                end if
            else
                bra_table_index=bra_term_index-8
                ket_table_index=ket_term_index-8
                if(w_numerators_0_5_group_2(bra_table_index,ket_table_index) >= 0) then
                    reduced_w_element=sqrt(real(w_numerators_0_5_group_2(bra_table_index,ket_table_index), kind=real64)/real(7, &
                        kind=real64))
                else
                    reduced_w_element=-sqrt(-real(w_numerators_0_5_group_2(bra_table_index,ket_table_index), kind=real64)/real(7, &
                        kind=real64))
                end if
            end if
        else
            write(error_unit,"(2(A,I0))") "bra_term_index = ", bra_term_index, ", ket_term_index = ", ket_term_index
            write(error_unit,"(A)") "Unsupported term or rank in evaluate_reduced_w_j_five_halves"
            stop
        end if
        return
    end subroutine evaluate_reduced_w_j_five_halves
end module jj_reduced_w_j_five_halves
