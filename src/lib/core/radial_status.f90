! A zero point denotes a failure not attributable to one grid sample.
module radial_status
    use iso_fortran_env, only: real64
    use ieee_arithmetic, only: ieee_is_finite
    use grasp_parameters, only: max_radial_points
    use radial_difference_coefficients, only: scf_origin_last
    implicit none (type, external)
    private
    public :: match_problem, positive_finite, binding_problem

    type, public :: radial_issue
        character(32) :: stage = "", reason = ""
        integer :: point = 0, orbital = 0, rank = 0
    end type
contains
    pure function match_problem(m,n) result(reason)
        integer, intent(in) :: m,n
        character(32) :: reason

        reason = ""
        if (n>max_radial_points.or.n<scf_origin_last+3) then
            reason = "invalid_grid"
        else if (m==0) then
            reason = "no_sign_change"
        else if (m<=scf_origin_last) then
            reason = "inside_origin"
        else if (m>n-2) then
            reason = "insufficient_tail"
        end if
    end function

    ! An ordered comparison with a quiet NaN can trap before MPI failure agreement.
    ! Fortran does not guarantee short-circuit evaluation of logical expressions.
    elemental logical function positive_finite(x,lower_bound) result(valid)
        real(real64), intent(in) :: x
        real(real64), optional, intent(in) :: lower_bound

        valid = ieee_is_finite(x)
        if (.not.valid) return
        valid = x>0
        if (present(lower_bound)) valid = x>lower_bound
    end function

    ! Check raw energy before any comparisons, then validate the actual
    ! binding used for propagation after the historical lower-bound rule.
    pure function binding_problem(energy,method,twocsq,raw) result(reason)
        real(real64), intent(in) :: energy,twocsq
        integer, intent(in) :: method
        logical, intent(in) :: raw
        character(32) :: reason

        reason = ""
        if (.not.ieee_is_finite(energy)) then
            reason = "nonfinite_binding"
        else if (.not.raw.and.energy<=0) then
            reason = "invalid_binding"
        else if (method>=3.and.energy>=twocsq) then
            reason = "no_decaying_tail"
        end if
    end function
end module radial_status
