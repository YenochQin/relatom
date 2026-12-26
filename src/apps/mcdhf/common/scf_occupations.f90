module scf_occupations
    use radial_status, only: radial_issue, positive_finite
    implicit none (type, external)
    private
    public :: check_occupations
contains
    subroutine check_occupations(issue)
        use orbital_csf_basis, only: orbital_count
        use scf_iteration_state, only: orbital_occupation_weights
        use fixed_orbital_flags, only: is_orbital_fixed
        type(radial_issue), intent(out) :: issue
        integer :: i

        do i=1,orbital_count
            if (is_orbital_fixed(i)) cycle
            if (.not.positive_finite(orbital_occupation_weights(i))) then
                issue = radial_issue("occupation","invalid_weight",orbital=i)
                return
            end if
        end do
    end subroutine
end module scf_occupations
