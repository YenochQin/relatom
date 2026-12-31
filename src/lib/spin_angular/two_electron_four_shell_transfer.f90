! Dispatch a pair transfer that changes four distinct occupations.
module two_electron_four_shell_transfer
    use two_electron_output, only: pair_terms
    implicit none (type, external)

    ! Module interface
    private
    public :: accumulate_four_shell_transfers
contains
    subroutine accumulate_four_shell_transfers(terms,bra_shell_1,bra_shell_2,ket_shell_1,ket_shell_2, &
        & output_rank)
        ! Module dependencies
        use iso_fortran_env, only: error_unit
        use csf_pair_angular_state,          only: peel_orbital_count
        use four_shell_transfer_12_34, only: accumulate_four_shell_transfer_12_34
        use four_shell_transfer_13_24, only: accumulate_four_shell_transfer_13_24
        use four_shell_transfer_14_23, only: accumulate_four_shell_transfer_14_23
        implicit none (type, external)

        ! Arguments
        type(pair_terms), intent(inout) :: terms
        integer, intent(in) :: bra_shell_1,bra_shell_2,ket_shell_1,ket_shell_2
        integer, optional, intent(in) :: output_rank
        if(peel_orbital_count <= 3)return
        ! Sort the four peel positions for the recoupling kernels. Case 1 means the first
        ! position belongs to the bra pair, and case 2 means it belongs to the ket pair.
        if(bra_shell_2 < ket_shell_1) then
            call accumulate_four_shell_transfer_12_34(terms,bra_shell_1,bra_shell_2,ket_shell_1, &
                & ket_shell_2,1,output_rank)
        else if(bra_shell_1 > ket_shell_2.and.bra_shell_2 > ket_shell_2) then
            call accumulate_four_shell_transfer_12_34(terms,ket_shell_1,ket_shell_2,bra_shell_1, &
                & bra_shell_2,2,output_rank)
        else if(bra_shell_2 > ket_shell_1.and.bra_shell_2 < ket_shell_2.and.bra_shell_1 < ket_shell_1) then
            call accumulate_four_shell_transfer_13_24(terms,bra_shell_1,ket_shell_1,bra_shell_2, &
                & ket_shell_2,1,output_rank)
        else if(bra_shell_2 > ket_shell_1.and.bra_shell_2 > ket_shell_2.and.bra_shell_1 > ket_shell_1) then
            call accumulate_four_shell_transfer_13_24(terms,ket_shell_1,bra_shell_1,ket_shell_2, &
                & bra_shell_2,2,output_rank)
        else if(bra_shell_2 > ket_shell_1.and.bra_shell_2 > ket_shell_2.and.bra_shell_1 < ket_shell_1) then
            call accumulate_four_shell_transfer_14_23(terms,bra_shell_1,ket_shell_1,ket_shell_2, &
                & bra_shell_2,1,output_rank)
        else if(bra_shell_2 > ket_shell_1.and.bra_shell_2 < ket_shell_2.and.bra_shell_1 > ket_shell_1) then
            call accumulate_four_shell_transfer_14_23(terms,ket_shell_1,bra_shell_1,bra_shell_2, &
                & ket_shell_2,2,output_rank)
        else
            write(error_unit,'(5x,"Error in accumulate_four_shell_transfers ")')
            stop
        end if
        return
    end subroutine accumulate_four_shell_transfers
end module two_electron_four_shell_transfer
