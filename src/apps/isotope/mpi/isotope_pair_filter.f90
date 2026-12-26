! Occupation prefilter for same-symmetry CSF pairs in distributed direct calculations.
module isotope_pair_filter
    use csf_quantum_queries, only: csf_occupation
    use orbital_csf_basis, only: orbital_count, orbital_kappa
    implicit none (type, external)
    private
    public :: occupation_change, screen_isotope_pair, scalar_transfer, one_body, two_body

    integer, parameter :: one_body = 1, two_body = 2

    type :: occupation_change
        integer :: count, orbital(4), delta(4)
        integer :: distance, transfers
    end type
contains
    logical function screen_isotope_pair(column, row, body_order, change) result(allowed)
        integer, intent(in) :: column, row, body_order
        type(occupation_change), intent(out) :: change
        integer :: orbital, difference

        ! Only the first count entries are defined. Rejected pairs may stop early.
        allowed = .false.
        change%count = 0
        change%distance = 0
        change%transfers = 0
        if (body_order /= one_body .and. body_order /= two_body) return
        if (column == row) then
            allowed = .true.
            return
        end if

        do orbital = 1, orbital_count
            difference = csf_occupation(orbital,column) - csf_occupation(orbital,row)
            if (difference == 0) cycle
            if (abs(difference) > body_order) return
            change%distance = change%distance + abs(difference)
            if (change%distance > 2*body_order) return
            change%count = change%count + 1
            change%orbital(change%count) = orbital
            change%delta(change%count) = difference
        end do

        ! Both CSFs have the same electron count. SMS also connects different
        ! couplings of the same configuration and transfers between unlike kappa.
        if (mod(change%distance,2) /= 0) return
        change%transfers = change%distance/2
        allowed = .true.
        if (body_order == one_body) allowed = scalar_transfer(change)
    end function screen_isotope_pair

    logical function scalar_transfer(change) result(allowed)
        type(occupation_change), intent(in) :: change
        allowed = change%transfers == 1 .and. change%count == 2
        if (allowed) allowed = orbital_kappa(change%orbital(1)) == orbital_kappa(change%orbital(2))
    end function scalar_transfer
end module isotope_pair_filter
