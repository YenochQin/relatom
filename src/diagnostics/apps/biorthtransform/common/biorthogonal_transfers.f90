module biorthogonal_transfers
    use iso_fortran_env, only: int64, real64
    use grasp_parameters, only: max_orbitals
    use transfer_pairs, only: map_transfer
    use biorthogonal_staging, only: append_transfer
    use biorthogonal_occupations, only: selected_csf
    use biorthogonal_profile, only: profile_enabled, profile_start, profile_stop, pair_filter, angular, emission
    use one_electron_scalar_coefficients, only: calculate_one_electron_scalar_coefficients
    implicit none (type, external)
    private
    public :: emit_transfer_row
contains
    subroutine emit_transfer_row(side, first, last, bra, groups, counts, visited, calls)
        integer, intent(in) :: side, first, last, bra, groups(:)
        integer(int64), intent(inout) :: counts(:)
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
            call map_transfer(first,bra,ket,p,q,weights(1),groups,counts,group,local_bra,local_ket,label)
            if (group==0) cycle
            if (profile_enabled) call profile_start(emission)
            call append_transfer(group,local_bra,local_ket,label,weights(1))
            if (profile_enabled) call profile_stop(emission)
        end do
    end subroutine
end module biorthogonal_transfers
