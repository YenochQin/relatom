module coulomb_terms
    use iso_fortran_env, only: real64
    use angular_term_storage, only: append_coulomb
    implicit none (type, external)
    private
    public :: pair_terms, put_coulomb

    type :: pair_terms
        integer :: interaction,bra,ket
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

end module coulomb_terms
