! Dispatch two-electron terms with a net transfer of one electron.
module single_transfer
    use two_electron_output, only: pair_terms
    implicit none (type, external)

    ! Module interface
    private
    public :: accumulate_two_electron_single_transfer
contains
    subroutine accumulate_two_electron_single_transfer(terms,bra_shell_1,bra_shell_2,ket_shell_1, &
        & ket_shell_2,output_rank)
        ! Module dependencies
        use iso_fortran_env, only: error_unit
        use csf_pair_angular_state,         only:  peel_orbital_count
        use single_transfer_triple_on_first_shell, only: accumulate_single_transfer_triple_on_first_shell
        use single_transfer_triple_on_second_shell, only: accumulate_single_transfer_triple_on_second_shell
        use spectator_transfer, only: accumulate_single_transfer_with_spectator_shell
        implicit none (type, external)

        ! Arguments
        type(pair_terms), intent(inout) :: terms
        integer, intent(in) :: bra_shell_1,bra_shell_2,ket_shell_1,ket_shell_2
        integer, optional, intent(in) :: output_rank
        if(peel_orbital_count <= 1)return
        if(bra_shell_2 == ket_shell_2) then
            if(bra_shell_1 == bra_shell_2.or.ket_shell_1 == bra_shell_2) then
                if(bra_shell_1 == ket_shell_1) call report_invalid_transfer()
                if(ket_shell_1 /= bra_shell_2) then
                    call accumulate_single_transfer_triple_on_second_shell(terms,ket_shell_1,bra_shell_1, &
                        & bra_shell_1,bra_shell_2,ket_shell_1, &
                        ket_shell_2,output_rank)
                else
                    call accumulate_single_transfer_triple_on_first_shell(terms,ket_shell_1,bra_shell_1, &
                        & bra_shell_1,bra_shell_2,ket_shell_1, &
                        ket_shell_2,output_rank)
                end if
            else
                call accumulate_single_transfer_with_spectator_shell(terms,ket_shell_1,bra_shell_1, &
                    & bra_shell_2,1,bra_shell_1,bra_shell_2, &
                    ket_shell_1,ket_shell_2,output_rank)
            end if
            return
        else if(bra_shell_1 == ket_shell_1) then
            if(bra_shell_2 == bra_shell_1.or.ket_shell_2 == bra_shell_1) then
                if(bra_shell_2 == ket_shell_2) call report_invalid_transfer()
                if(ket_shell_2 /= bra_shell_1) then
                    call accumulate_single_transfer_triple_on_second_shell(terms,ket_shell_2,bra_shell_2, &
                        & bra_shell_1,bra_shell_2,ket_shell_1, &
                        ket_shell_2,output_rank)
                else
                    call accumulate_single_transfer_triple_on_first_shell(terms,ket_shell_2,bra_shell_2, &
                        & bra_shell_1,bra_shell_2,ket_shell_1, &
                        ket_shell_2,output_rank)
                end if
            else
                call accumulate_single_transfer_with_spectator_shell(terms,ket_shell_2,bra_shell_2, &
                    & bra_shell_1,1,bra_shell_1,bra_shell_2, &
                    ket_shell_1,ket_shell_2,output_rank)
            end if
            return
        else if(bra_shell_1 == ket_shell_2) then
            if(bra_shell_2 == bra_shell_1.or.ket_shell_1 == bra_shell_1) then
                if(bra_shell_2 == ket_shell_1) call report_invalid_transfer()
                if(ket_shell_1 /= ket_shell_2) then
                    call accumulate_single_transfer_triple_on_second_shell(terms,ket_shell_1,bra_shell_2, &
                        & bra_shell_1,bra_shell_2,ket_shell_1, &
                        ket_shell_2,output_rank)
                else
                    call accumulate_single_transfer_triple_on_first_shell(terms,ket_shell_1,bra_shell_2, &
                        & bra_shell_1,bra_shell_2,ket_shell_1, &
                        ket_shell_2,output_rank)
                end if
            else
                call accumulate_single_transfer_with_spectator_shell(terms,ket_shell_1,bra_shell_2, &
                    & bra_shell_1,2,bra_shell_1,bra_shell_2, &
                    ket_shell_2,ket_shell_1,output_rank)
            end if
            return
        else if(bra_shell_2 == ket_shell_1) then
            if(bra_shell_1 == bra_shell_2.or.ket_shell_2 == bra_shell_2) then
                if(bra_shell_1 == ket_shell_2) call report_invalid_transfer()
                if(ket_shell_2 /= bra_shell_2) then
                    call accumulate_single_transfer_triple_on_second_shell(terms,ket_shell_2,bra_shell_1, &
                        & bra_shell_1,bra_shell_2,ket_shell_1, &
                        ket_shell_2,output_rank)
                else
                    call accumulate_single_transfer_triple_on_first_shell(terms,ket_shell_2,bra_shell_1, &
                        & bra_shell_1,bra_shell_2,ket_shell_1, &
                        ket_shell_2,output_rank)
                end if
            else
                call accumulate_single_transfer_with_spectator_shell(terms,ket_shell_2,bra_shell_1, &
                    & bra_shell_2,2,bra_shell_1,bra_shell_2, &
                    ket_shell_2,ket_shell_1,output_rank)
            end if
            return
        end if
        call report_invalid_transfer()

    contains
        subroutine report_invalid_transfer()
            write(error_unit,'(5x,"Error in accumulate_two_electron_single_transfer")')
            stop
        end subroutine report_invalid_transfer
    end subroutine accumulate_two_electron_single_transfer
end module single_transfer
