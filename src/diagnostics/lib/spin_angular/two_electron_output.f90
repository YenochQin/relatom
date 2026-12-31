module two_electron_output
    use iso_fortran_env, only: real64
    use coulomb_terms, only: pair_terms,put_coulomb
    use breit_angular_coefficient_buffer, only: collect_breit_angular_coefficient
    implicit none (type, external)
    private
    public :: pair_terms, put_coulomb, put_breit
contains
    subroutine put_breit(terms,k,a,b,c,d,code,value)
        type(pair_terms), intent(inout) :: terms
        integer, intent(in) :: k,a,b,c,d,code
        real(real64), intent(in) :: value
        call collect_breit_angular_coefficient(terms%bra,terms%ket,k,a,b,c,d,code,value)
    end subroutine
end module two_electron_output
