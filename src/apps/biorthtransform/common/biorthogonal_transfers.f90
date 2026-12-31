module biorthogonal_transfers
    use iso_fortran_env, only: int64, real64
    use grasp_parameters, only: max_orbitals
    use transfer_pairs, only: map_transfer
    use biorthogonal_staging, only: append_transfer
    use biorthogonal_occupations, only: selected_csf
    use one_electron_scalar_coefficients, only: calculate_one_electron_scalar_coefficients
    implicit none (type, external)
    private
    public :: emit_transfer_row
contains
    subroutine emit_transfer_row(side, first, last, bra, groups, counts)
        integer, intent(in) :: side, first, last, bra, groups(:)
        integer(int64), intent(inout) :: counts(:)
        integer :: ket, p, q, group, label, local_bra, local_ket
        real(real64) :: weights(max_orbitals)
        logical :: selected

        selected = selected_csf(side,bra)
        if (.not.selected) return
        do ket = first,last
            if (bra == ket) cycle
            call calculate_one_electron_scalar_coefficients(bra,ket,p,q,weights)
            call map_transfer(first,bra,ket,p,q,weights(1),groups,counts,group,local_bra,local_ket,label)
            if (group==0) cycle
            call append_transfer(group,local_bra,local_ket,label,weights(1))
        end do
    end subroutine
end module biorthogonal_transfers
