module coulomb_terms
    use iso_fortran_env, only: real64
    use mcp_coefficient_output, only: buffer_mcp_coefficient
    implicit none (type, external)
    private
    public :: pair_terms, put_coulomb

    type :: pair_terms
        integer :: interaction, bra, ket
    end type
contains
    subroutine put_coulomb(terms,a,b,c,d,k,value,output_rank)
        type(pair_terms), intent(inout) :: terms
        integer, intent(in) :: a,b,c,d,k
        real(real64), intent(in) :: value
        integer, optional, intent(in) :: output_rank
        call buffer_mcp_coefficient(terms%bra,terms%ket,a,b,c,d,k,value,output_rank)
    end subroutine

end module coulomb_terms
