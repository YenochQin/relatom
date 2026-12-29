! Check whether CSF occupations can be connected by a one-electron operator.
module one_electron_csf_filter
    use grasp_parameters, only: max_orbitals
    use orbital_csf_basis, only: orbital_count
    use csf_quantum_queries, only: csf_occupation_pair
    implicit none (type, external)
    private
    public :: check_one_electron_csf_pair, scan_one_electron_occupations
contains
    ! The standalone filter must not overwrite an existing angular workspace.
    integer function check_one_electron_csf_pair(bra_csf_index, ket_csf_index) result(allowed)
        integer, intent(in) :: bra_csf_index, ket_csf_index
        integer :: bra(max_orbitals), ket(max_orbitals), added, removed

        allowed = merge(1,0,scan_one_electron_occupations(bra_csf_index,ket_csf_index,bra,ket,added,removed))
    end function check_one_electron_csf_pair

    ! Only an accepted pair has complete occupation arrays. The two transfer
    ! orbitals are zero for equal occupations, even for distinct couplings.
    logical function scan_one_electron_occupations(bra_index, ket_index, bra, ket, added, removed) result(allowed)
        integer, intent(in) :: bra_index, ket_index
        integer, intent(out) :: bra(max_orbitals), ket(max_orbitals), added, removed
        integer :: orbital, delta, changes

        allowed = .false.
        added = 0
        removed = 0
        changes = 0
        do orbital = 1,orbital_count
            call csf_occupation_pair(orbital,bra_index,ket_index,bra(orbital),ket(orbital))
            delta = bra(orbital)-ket(orbital)
            if (delta == 0) cycle
            changes = changes+1
            if (abs(delta) > 1 .or. changes > 2) return
            if (delta > 0) then
                added = orbital
            else
                removed = orbital
            end if
        end do
        allowed = changes == 0 .or. (added /= 0 .and. removed /= 0)
    end function scan_one_electron_occupations
end module one_electron_csf_filter
