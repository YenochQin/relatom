module isotope_sequence
    use isotope_matrix_elements, only: isotope_terms, local_one_body, local_sms
    use isotope_fixed_groups, only: merge_groups
    use isotope_fixed_groups, only: isotope_timer
    implicit none (type, external)
    private
    public :: contract
contains
    subroutine contract(terms)
        type(isotope_terms), intent(in) :: terms
        type(isotope_timer) :: timer

        call timer%start(0,terms%one_hit,terms%sms_hit,.false.)
        call local_one_body(terms,.false.)
        call timer%mark("one_body")
        call local_sms(terms,.false.)
        call timer%mark("sms")
        call merge_groups()
        call timer%mark("merge")
    end subroutine
end module isotope_sequence
