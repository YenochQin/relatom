! Look up a completely reduced creation or annihilation matrix element.
module jj_reduced_cfp
    implicit none (type, external)

    ! Module interface
    private
    public :: evaluate_jj_reduced_cfp
contains
    subroutine evaluate_jj_reduced_cfp(two_orbital_j,bra_term_index,two_bra_q,two_bra_term_j,ket_term_index,two_ket_q, &
        two_ket_term_j,reduced_cfp)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: error_unit
        use, intrinsic :: iso_fortran_env, only: real64
        use numeric_constants,          only: zero
        use jj_reduced_coefficients, only: first_opposite_parity_terms_low_j, first_same_parity_terms_low_j
        use jj_reduced_cfp_two_electron_terms, only: evaluate_two_electron_reduced_cfp
        use jj_reduced_cfp_j_nine_halves, only: evaluate_reduced_cfp_j_nine_halves
        implicit none (type, external)

        ! Arguments
        integer,      intent(in)  :: two_orbital_j, bra_term_index, two_bra_q, two_bra_term_j, ket_term_index, &
            two_ket_q, two_ket_term_j
        real(real64), intent(out) :: reduced_cfp

        ! Local declarations
        integer :: cfp_row, cfp_column, twice_phase_exponent,  lower_term_index, upper_term_index

        ! Initial values
        integer, parameter :: cfp_numerators_two_j_3(1, 2) = reshape([ &
            12, 20 ], [1, 2])
        integer, parameter :: cfp_denominators_two_j_3(1, 2) = reshape([ &
            1, 1 ], [1, 2])
        integer, parameter :: cfp_numerators_two_j_5(3, 3) = reshape([ &
            -24, 0, 0, -30, 120, -90, -54, -48, 330 ], [3, 3])
        integer, parameter :: cfp_denominators_two_j_5(3, 3) = reshape([ &
            1, 1, 1, 1, 7, 7, 1, 7, 7 ], [3, 3])
        integer, parameter :: cfp_numerators_two_j_7(6, 8) = reshape([ &
            0, 0, -40, 0, 0, 0, -54, -33, -40, -65, 30, 0, 88, -1, 0, -1755, -40, 0, 198, -36, -72, 4500, -234, &
            -360, -78, 156, 0, 108, -30, 96, 66, 49, 0, 27, 130, 136, 0, 195, -104, -245, -624, 1224, 0, 0, 0, &
            2720, -2448, -7752 ], [6, 8])
        integer, parameter :: cfp_denominators_two_j_7(6, 8) = reshape([ &
            1, 1, 1, 1, 1, 1, 7, 1, 1, 7, 1, 1, 7, 1, 1, 77, 11, 1, 7, 11, 1, 77, 11, 11, 35, 5, 1, 91, 1, 13, &
            5, 5, 1, 1, 7, 7, 1, 11, 1, 11, 11, 11, 1, 1, 1, 143, 77, 91 ], [6, 8])
        reduced_cfp=zero
        if(two_orbital_j > 37) return
        if(two_orbital_j <= 9) then
            if(bra_term_index < 300) then
                if(first_same_parity_terms_low_j(bra_term_index) /= first_opposite_parity_terms_low_j(ket_term_index)) &
                    return
                if(bra_term_index < ket_term_index) then
                    lower_term_index=bra_term_index
                    upper_term_index=ket_term_index
                else
                    lower_term_index=ket_term_index
                    upper_term_index=bra_term_index
                end if
            end if
        end if

        ! Recover the reduced element from tabulated signed squares and denominators.
        if(two_orbital_j == 1) then
            reduced_cfp=-2
        else if(two_orbital_j == 3)then
            cfp_row=lower_term_index-2
            cfp_column=upper_term_index-3
            reduced_cfp=-sqrt(real(cfp_numerators_two_j_3(cfp_row,cfp_column), kind=real64)/real(cfp_denominators_two_j_3(cfp_row, &
                cfp_column), kind=real64))
        else if(two_orbital_j == 5)then
            cfp_row=lower_term_index-5
            cfp_column=upper_term_index-8
            if(cfp_numerators_two_j_5(cfp_row,cfp_column) >= 0) then
                reduced_cfp=sqrt(real(cfp_numerators_two_j_5(cfp_row,cfp_column), &
                    kind=real64)/real(cfp_denominators_two_j_5(cfp_row, &
                    cfp_column), kind=real64))
            else
                reduced_cfp=-sqrt(-real(cfp_numerators_two_j_5(cfp_row,cfp_column), kind=real64)/ &
                    real(cfp_denominators_two_j_5(cfp_row,cfp_column), kind=real64))
            end if
        else if(two_orbital_j == 7)then
            cfp_row=lower_term_index-11
            cfp_column=upper_term_index-17
            if(cfp_numerators_two_j_7(cfp_row,cfp_column) >= 0) then
                reduced_cfp=sqrt(real(cfp_numerators_two_j_7(cfp_row,cfp_column), &
                    kind=real64)/real(cfp_denominators_two_j_7(cfp_row, &
                    cfp_column), kind=real64))
            else
                reduced_cfp=-sqrt(-real(cfp_numerators_two_j_7(cfp_row,cfp_column), kind=real64)/ &
                    real(cfp_denominators_two_j_7(cfp_row,cfp_column), kind=real64))
            end if
        else if(two_orbital_j == 9) then
            if(bra_term_index > 300) then
                if(ket_term_index < 300) then
                    write(error_unit,"(A)") " ERROR IN  evaluate_jj_reduced_cfp "
                    stop
                end if
                if(two_orbital_j == two_ket_term_j) then
                    call evaluate_two_electron_reduced_cfp(bra_term_index,ket_term_index,two_orbital_j,reduced_cfp)
                else
                    call evaluate_two_electron_reduced_cfp(ket_term_index,bra_term_index,two_orbital_j,reduced_cfp)
                    twice_phase_exponent=two_bra_q-two_ket_q+two_bra_term_j-two_ket_term_j+two_orbital_j-1
                    if((twice_phase_exponent/4)*4 /= twice_phase_exponent)reduced_cfp=-reduced_cfp
                end if
            else
                call evaluate_reduced_cfp_j_nine_halves(bra_term_index,two_bra_q,two_bra_term_j,ket_term_index,two_ket_q, &
                    & two_ket_term_j,reduced_cfp)
                if(bra_term_index > ket_term_index) then
                    if(mod(two_bra_q+two_bra_term_j-two_ket_q-two_ket_term_j+two_orbital_j-1,4) /= 0) reduced_cfp=-reduced_cfp
                end if
                write(error_unit,"(A)") " Unsupported term in evaluate_jj_reduced_cfp"
                stop
            end if
        else
            if(two_orbital_j == two_ket_term_j) then
                call evaluate_two_electron_reduced_cfp(bra_term_index,ket_term_index,two_orbital_j,reduced_cfp)
            else
                call evaluate_two_electron_reduced_cfp(ket_term_index,bra_term_index,two_orbital_j,reduced_cfp)
                twice_phase_exponent=two_bra_q-two_ket_q+two_bra_term_j-two_ket_term_j+two_orbital_j-1
                if((twice_phase_exponent/4)*4 /= twice_phase_exponent)reduced_cfp=-reduced_cfp
            end if
        end if
        if(two_orbital_j < 9) then
            if(bra_term_index > ket_term_index) then
                if(mod(two_bra_q+two_bra_term_j-two_ket_q-two_ket_term_j+two_orbital_j-1,4) /= 0) reduced_cfp=-reduced_cfp
            end if
        end if
        return
    end subroutine evaluate_jj_reduced_cfp
end module jj_reduced_cfp
