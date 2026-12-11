! Decode 2Q, twice the seniority and 2J from the lowest three base-100 digits of a subshell term.
module jj_subshell_term_decoding
    implicit none (type, external)

    ! Module interface
    private
    public :: decode_jj_subshell_term
contains
    subroutine decode_jj_subshell_term(term_index,two_orbital_j,two_q,two_seniority,two_term_j)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: error_unit
        use subshell_term_multiplicities, only: packed_term_codes_low_j
        use high_j_subshell_term_data, only: packed_term_codes_high_j, packed_term_codes_two_j_9
        use packed_integer_digit, only: extract_packed_integer_digit
        implicit none (type, external)

        ! Arguments
        integer, intent(in)  :: two_orbital_j, term_index
        integer, intent(out) :: two_q, two_seniority, two_term_j

        ! Local declarations
        integer :: packed_term_code, unoffset_term_index

        ! Select the term table from 2j and decode the offset used for the few-electron j = 9/2 terms.
        if(two_orbital_j < 9) then
            packed_term_code=packed_term_codes_low_j(term_index)
        else if(two_orbital_j == 9) then
            if(term_index > 300) then
                unoffset_term_index=term_index-300
                packed_term_code=packed_term_codes_two_j_9(unoffset_term_index)
            else
                write (error_unit, *)  "ERROR in decode_jj_subshell_term"
                stop
            end if
        else
            packed_term_code=packed_term_codes_high_j(term_index)
        end if
        two_q=extract_packed_integer_digit(packed_term_code,3,100)
        two_seniority=extract_packed_integer_digit(packed_term_code,2,100)
        two_term_j=extract_packed_integer_digit(packed_term_code,1,100)
        return
    end subroutine decode_jj_subshell_term
end module jj_subshell_term_decoding
