module memory_comparison
    use iso_fortran_env, only: int64
    use memory_arithmetic, only: unknown, unlimited, checked_add, remaining
    implicit none (type, external)
    private
    ! Diagnostic only. A zero lower bound cannot establish that the stage fits.
    type, public :: budget_comparison
        integer(int64) :: minimum_gap = unknown, margin = unknown, gap = unknown
        character(24) :: status = 'unobserved'
    end type
    public :: compare_budget
contains
    ! The caller supplies a concurrent increment, never an elastic ceiling.
    ! A negative observation is not a byte count. Keep the original sentinel
    ! in the report, even when another scope has a known shortfall.
    pure function compare_budget(headroom,pending,delta,uncertainty,hard) result(comparison)
        integer(int64), intent(in) :: headroom,pending,delta,uncertainty
        logical, intent(in) :: hard
        type(budget_comparison) :: comparison
        integer(int64) :: base,total

        base = checked_add(pending,delta)
        if (base < 0 .or. uncertainty < unknown) then
            comparison%status = 'invalid_requirements'
            return
        end if
        if (headroom == unlimited) comparison%status = 'unlimited'
        if (headroom < 0) return
        comparison%minimum_gap = remaining(base,headroom)
        comparison%margin = remaining(headroom,base)
        if (base > headroom) then
            comparison%status = merge('hard_shortfall    ','estimate_shortfall',hard)
        else
            comparison%status = 'uncalibrated'
        end if
        if (uncertainty == unknown) return
        total = checked_add(base,uncertainty)
        if (total < 0) then
            comparison%status = 'invalid_requirements'
            return
        end if
        comparison%gap = remaining(total,headroom)
        if (base <= headroom) then
            comparison%status = 'within_model'
            if (total > headroom) comparison%status = 'uncertainty_shortfall'
        end if
    end function

end module memory_comparison
