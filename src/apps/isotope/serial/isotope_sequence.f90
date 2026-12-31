module isotope_sequence
    use isotope_matrix_elements, only: isotope_terms, local_one_body, local_sms
    use isotope_fixed_groups, only: merge_groups
    implicit none (type, external)
    private
    public :: contract
contains
    subroutine contract(terms)
        type(isotope_terms), intent(in) :: terms

        call local_one_body(terms,.false.)
        call local_sms(terms,.false.)
        call merge_groups()
    end subroutine
end module isotope_sequence
