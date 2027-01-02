module two_electron_interactions
    use two_electron_shells, only: accumulate_shell_terms
    use two_electron_output, only: pair_terms
    use closed_shell_mcp, only: calculate_closed_shell_mcp
    use csf_pair_angular_state, only: core_orbital_count, peel_orbital_count
    implicit none (type, external)
    private
    public :: evaluate_pair
contains
    subroutine evaluate_pair(terms,coefficient_consumer,include_closed_shell_terms,output_rank)
        type(pair_terms), intent(inout) :: terms
        procedure(calculate_closed_shell_mcp) :: coefficient_consumer
        integer, intent(in) :: include_closed_shell_terms
        integer, optional, intent(in) :: output_rank
        integer :: outer,inner,bra,ket
        bra=terms%bra
        ket=terms%ket
        call accumulate_shell_terms(terms,bra,ket,output_rank)
        ! A diagonal has zero occupation differences. The callback is only
        ! required for the final core/core and peel/core products.
        if (include_closed_shell_terms < 1 .or. terms%bra /= terms%ket) return
        do outer=1,core_orbital_count
            do inner=1,outer
                call coefficient_consumer(terms,inner,2,outer)
            end do
            do inner=1,peel_orbital_count
                call coefficient_consumer(terms,inner,1,outer)
            end do
        end do
    end subroutine
end module two_electron_interactions
