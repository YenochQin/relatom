! The producer owns the length of the current pair's output. No pair
! identity is forwarded through the recoupling or storage routines.
module two_electron_output
    use iso_fortran_env, only: real64
    use angular_term_storage, only: append_term, append_coulomb
    implicit none (type, external)
    private
    public :: pair_terms, put_coulomb, put_breit

    type :: pair_terms
        integer :: interaction = 1
        integer :: count = 0
    end type
contains
    subroutine put_coulomb(terms,a,b,c,d,k,value,output_rank)
        type(pair_terms), intent(inout) :: terms
        integer, intent(in) :: a,b,c,d,k
        real(real64), intent(in) :: value
        integer, optional, intent(in) :: output_rank
        call append_coulomb(terms%count,a,b,c,d,k,value,output_rank)
    end subroutine

    subroutine put_breit(terms,k,a,b,c,d,code,value)
        type(pair_terms), intent(inout) :: terms
        integer, intent(in) :: k,a,b,c,d,code
        real(real64), intent(in) :: value
        call append_term(terms%count,[a,b,c,d,k,code],value)
    end subroutine
end module two_electron_output
