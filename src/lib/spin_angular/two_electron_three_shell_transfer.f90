! Dispatch pair splitting or joining among three subshells.
module two_electron_three_shell_transfer
    use two_electron_output, only: pair_terms
    implicit none (type, external)

    ! Module interface
    private
    public :: accumulate_three_shell_transfers
contains
    subroutine accumulate_three_shell_transfers(terms,bra_shell_1,bra_shell_2,ket_shell_1,ket_shell_2, &
        & output_rank)
        ! Module dependencies
        use iso_fortran_env, only: error_unit
        use csf_pair_angular_state,            only: peel_orbital_count
        use three_shell_pair_split_or_join, only: accumulate_three_shell_pair_split_or_join
        implicit none (type, external)

        ! Arguments
        type(pair_terms), intent(inout) :: terms
        integer, intent(in) :: bra_shell_1,bra_shell_2,ket_shell_1,ket_shell_2
        integer, optional, intent(in) :: output_rank
        if(peel_orbital_count <= 2)return
        if(bra_shell_1 == bra_shell_2) then
            call accumulate_three_shell_pair_split_or_join(terms,ket_shell_1,ket_shell_2,bra_shell_1,1, &
                & bra_shell_1,bra_shell_2, &
                ket_shell_1,ket_shell_2,output_rank)
        else if(ket_shell_1 == ket_shell_2) then
            call accumulate_three_shell_pair_split_or_join(terms,bra_shell_1,bra_shell_2,ket_shell_1,2, &
                & bra_shell_1,bra_shell_2, &
                ket_shell_1,ket_shell_2,output_rank)
        else
            write(error_unit,'(5x,"Error in accumulate_three_shell_transfers ")')
            stop
        end if
        return
    end subroutine accumulate_three_shell_transfers
end module two_electron_three_shell_transfer
