! Stores list offsets by multipole rank for the two Breit integral groups.
module breit_rank_offsets
    use grasp_parameters, only: maximum_orbital_two_j
    implicit none (type, external)

    ! Module constants
    integer, parameter :: maximum_breit_multipole_rank = maximum_orbital_two_j

    ! Module state
    integer :: first_breit_integral_group_offsets(0:maximum_breit_multipole_rank+2), &
        second_breit_integral_group_offsets(0:maximum_breit_multipole_rank+1)
contains
    pure logical function valid_breit_order(group,k) result(valid)
        integer, intent(in) :: group,k

        valid = group >= 1 .and. group <= 6 .and. k >= 0 .and. k <= maximum_breit_multipole_rank+1
        if (group == 2 .or. group == 6) valid = k >= 1 .and. k <= maximum_breit_multipole_rank
    end function
end module breit_rank_offsets
