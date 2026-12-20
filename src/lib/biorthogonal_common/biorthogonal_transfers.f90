module biorthogonal_transfers
    use iso_fortran_env, only: int64, real64
    use grasp_parameters, only: max_orbitals, orbital_index_radix
    use orbital_csf_basis, only: orbital_kappa
    use biorthogonal_subshell_layout, only: kappa_coefficient_units
    use biorthogonal_orbital_order, only: initial_orbital_order_code, final_orbital_order_code
    use biorthogonal_occupations, only: selected_csf
    use biorthogonal_profile, only: profile_enabled, profile_start, profile_stop, pair_filter, angular, emission
    use one_electron_scalar_coefficients, only: calculate_one_electron_scalar_coefficients
    implicit none (type, external)
    private
    public :: emit_transfer_row
contains
    subroutine emit_transfer_row(side, first, last, bra, groups, counts, visited, calls)
        integer, intent(in) :: side, first, last, bra, groups(:)
        integer, intent(inout) :: counts(:)
        integer(int64), intent(inout) :: visited, calls
        integer :: ket, p, q, group, label, local_bra, local_ket
        real(real64) :: weights(max_orbitals)
        logical :: selected

        if (profile_enabled) call profile_start(pair_filter)
        selected = selected_csf(side,bra)
        if (profile_enabled) call profile_stop(pair_filter)
        if (.not.selected) return
        do ket = first,last
            if (profile_enabled) visited = visited + 1
            if (bra == ket) cycle
            if (profile_enabled) then
                calls = calls + 1
                call profile_start(angular)
            end if
            call calculate_one_electron_scalar_coefficients(bra,ket,p,q,weights)
            if (profile_enabled) call profile_stop(angular)
            if (p == 0) cycle
            if (p == q .or. orbital_kappa(p) /= orbital_kappa(q)) cycle
            if (.not.(abs(weights(1)) > 1.0e-10_real64)) cycle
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
            if (counts(group) >= huge(0)-1) error stop "Biorthogonal transfer count exceeds index capacity"
            counts(group) = counts(group) + 1
            if (profile_enabled) call profile_start(emission)
            write(kappa_coefficient_units(group)) local_bra, local_ket, label, weights(1)
            if (profile_enabled) call profile_stop(emission)
        end do
    end subroutine
end module biorthogonal_transfers
