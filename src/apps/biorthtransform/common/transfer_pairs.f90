module transfer_pairs
    use iso_fortran_env, only: real64, int64
    use grasp_parameters, only: orbital_index_radix
    use orbital_csf_basis, only: orbital_kappa
    use biorthogonal_orbital_order, only: initial_orbital_order_code, final_orbital_order_code
    implicit none (type, external)
    private
    public :: map_transfer
contains
    subroutine map_transfer(first,bra,ket,p,q,weight,groups,counts,group,local_bra,local_ket,label)
        integer, intent(in) :: first,bra,ket,p,q,groups(:)
        real(real64), intent(in) :: weight
        integer(int64), intent(inout) :: counts(:)
        integer, intent(out) :: group,local_bra,local_ket,label
        group = 0
        if (p == 0) return
        if (p == q .or. orbital_kappa(p) /= orbital_kappa(q)) return
        if (.not.(abs(weight) > 1.0e-10_real64)) return
        group = groups(p)
        if (initial_orbital_order_code == 0 .and. final_orbital_order_code == 0) then
            label = p*orbital_index_radix + q
            local_bra = bra-first+1
            local_ket = ket-first+1
        else if (initial_orbital_order_code == 1 .and. final_orbital_order_code == 1) then
            label = q*orbital_index_radix + p
            local_bra = ket-first+1
            local_ket = bra-first+1
        else
            error stop "Incompatible biorthogonal orbital order codes"
        end if
        counts(group) = counts(group) + 1
    end subroutine
end module transfer_pairs
