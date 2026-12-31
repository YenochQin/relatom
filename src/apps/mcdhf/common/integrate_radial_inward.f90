module integrate_radial_inward_interface
    use iso_fortran_env, only: real64
    use grasp_parameters, only: max_radial_points
    use radial_status, only: radial_issue
    use radial_tail_system, only: tail_system, paired_tail=>homogeneous_tail, eliminate, backsolve
    implicit none (type, external)
    private
    public :: integrate_radial_inward, paired_tail
contains
    subroutine integrate_radial_inward(orbital_index,match,p,q,last,failed,issue,pair)
        integer, intent(in) :: orbital_index,match
        real(real64), intent(inout) :: p(max_radial_points),q(max_radial_points)
        integer, intent(out) :: last
        logical, intent(out) :: failed
        type(radial_issue), intent(inout) :: issue
        type(paired_tail), optional, intent(inout) :: pair
        type(tail_system) :: system

        call eliminate(system,orbital_index,match,p,last,failed,issue,pair)
        if (failed) return
        if (present(pair)) then
            call backsolve(system,match,last,pair%hp,pair%hq,system%h_rhs_p,system%h_rhs_q,.true.,failed,issue)
            if (failed) return
        end if
        call backsolve(system,match,last,p,q,system%rhs_p,system%rhs_q,.false.,failed,issue)
        if (.not.failed) issue=radial_issue()
    end subroutine
end module integrate_radial_inward_interface
