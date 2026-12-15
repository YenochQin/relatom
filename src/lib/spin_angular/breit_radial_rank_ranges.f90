! Find Breit radial-order ranges and classify the direct and exchange coincidences.
module breit_radial_rank_ranges
    implicit none (type, external)

    ! Module interface
    private
    public :: breit_rank_bounds
contains
    subroutine breit_rank_bounds(integral_orbitals, two_kappas, two_j_plus_one, first_direct_nu, direct_nu_count, &
        first_exchange_nu, exchange_nu_count, direct_integral_type, exchange_integral_type)
        implicit none (type, external)

        ! Arguments
        integer, intent(out) :: first_direct_nu
        integer, intent(out) :: direct_nu_count
        integer, intent(out) :: first_exchange_nu
        integer, intent(out) :: exchange_nu_count
        integer, intent(out) :: direct_integral_type
        integer, intent(out) :: exchange_integral_type
        integer, intent(in) :: integral_orbitals(4)
        integer, intent(in) :: two_kappas(4)
        integer, intent(in) :: two_j_plus_one(4)

        ! A common tensor rank must exist before expanding K into the three possible radial orders.
        first_exchange_nu = 0
        exchange_nu_count = 0
        exchange_integral_type = -1
        direct_integral_type = -1
        call paired_orders(two_kappas, two_j_plus_one, 3, 4, first_direct_nu, direct_nu_count)
        if (direct_nu_count > 0) then
            ! Cases 1, 2 and 3 have zero, one and two coincident direct pairs, respectively.
            direct_integral_type = 1
            if (integral_orbitals(1)==integral_orbitals(3) .and. integral_orbitals(2)/=integral_orbitals(4) .or. &
                integral_orbitals(1)/=integral_orbitals(3) .and. integral_orbitals(2)==integral_orbitals(&
                4)) direct_integral_type = 2
            if (integral_orbitals(1)==integral_orbitals(3) .and. integral_orbitals(2)==integral_orbitals(4)) &
                direct_integral_type = 3
        end if

        if (integral_orbitals(1) == integral_orbitals(2) .or. integral_orbitals(3) == integral_orbitals(4)) return
        call paired_orders(two_kappas, two_j_plus_one, 4, 3, first_exchange_nu, exchange_nu_count)
        if (exchange_nu_count == 0) return
        ! In the exchange path a single coincidence uses case 2. Identical bra and ket
        ! pairs in the original order use case 4, before the kernel swaps the ket labels.
        exchange_integral_type = 1
        if (integral_orbitals(1)==integral_orbitals(4) .and. integral_orbitals(2)/=integral_orbitals(3) .or. &
            integral_orbitals(1)/=integral_orbitals(4) .and. integral_orbitals(2)==integral_orbitals(3)&
            ) exchange_integral_type = 2
        if (integral_orbitals(1)==integral_orbitals(3) .and. integral_orbitals(2)==integral_orbitals(4)) &
            exchange_integral_type = 4
        return
    end subroutine breit_rank_bounds

    pure subroutine paired_orders(kappas, degeneracy, c, d, first, count)
        integer, intent(in) :: kappas(4), degeneracy(4), c, d
        integer, intent(out) :: first, count
        integer :: lower, upper, parity_ac, parity_bd

        first = 0
        count = 0
        lower = max(1, abs(degeneracy(1)-degeneracy(c))/2, abs(degeneracy(2)-degeneracy(d))/2)
        upper = min(degeneracy(1)+degeneracy(c),degeneracy(2)+degeneracy(d))/2 - 1
        if (upper < lower) return
        ! nu + l_a + l_c and nu + l_b + l_d must both be odd.
        parity_ac = mod((degeneracy(1)+degeneracy(c))/2 + merge(1,0,kappas(1)*kappas(c)>0),2)
        parity_bd = mod((degeneracy(2)+degeneracy(d))/2 + merge(1,0,kappas(2)*kappas(d)>0),2)
        if (parity_ac /= parity_bd) return
        first = lower-1
        if (mod(first,2) /= parity_ac) first = first+1
        count = (upper+1-first)/2 + 1
    end subroutine paired_orders
end module breit_radial_rank_ranges
