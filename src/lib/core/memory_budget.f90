! Byte counts are nonnegative. Keep missing observations out of arithmetic.
module memory_budget
    use iso_fortran_env, only: int64
    implicit none (type, external)
    private
    integer(int64), parameter, public :: unknown = -1, unlimited = -2, read_failed = -3, invalid = -4
    integer(int64), parameter, public :: mib = 1048576_int64
    public :: checked_add, checked_product, aligned_size, remaining, fits_count, scope_budget

    type, public :: memory_decision
        integer(int64) :: available = unknown, reserve = unknown, elastic = unknown, deficit = unknown
        character(32) :: source = 'unknown_headroom'
    end type

    ! Diagnostic only. A zero lower bound cannot establish that the stage fits.
    type, public :: budget_comparison
        integer(int64) :: minimum_gap = unknown, margin = unknown, gap = unknown
        character(24) :: status = 'unobserved'
    end type
    public :: compare_budget
contains
    pure integer(int64) function checked_add(a,b) result(total)
        integer(int64), intent(in) :: a,b
        total = invalid
        if (min(a,b) < 0) return
        if (a <= huge(a)-b) total = a+b
    end function

    pure integer(int64) function checked_product(a,b) result(total)
        integer(int64), intent(in) :: a,b
        total = invalid
        if (min(a,b) < 0) return
        if (a <= huge(a)/max(1_int64,b)) total = a*b
    end function

    pure integer(int64) function aligned_size(bytes,alignment) result(total)
        integer(int64), intent(in) :: bytes,alignment
        total = invalid
        if (bytes < 0 .or. alignment <= 0) return
        total = checked_add(bytes,modulo(-bytes,alignment))
    end function

    pure integer(int64) function remaining(limit,used) result(bytes)
        integer(int64), intent(in) :: limit,used
        bytes = limit
        if (limit < 0) return
        bytes = used
        if (used >= 0) bytes = max(0_int64,limit-used)
    end function

    ! Supply the bound of the actual destination (array, offset or MPI count).
    pure logical function fits_count(value,maximum)
        integer(int64), intent(in) :: value,maximum
        fits_count = value >= 0 .and. value <= maximum
    end function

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

    pure function scope_budget(headroom,pending,mandatory) result(decision)
        integer(int64), intent(in) :: headroom,pending,mandatory
        type(memory_decision) :: decision
        if (min(headroom,pending,mandatory) < 0) return
        decision%reserve = headroom-headroom/2
        decision%available = remaining(headroom/2,pending)
        decision%elastic = remaining(decision%available,mandatory)
        decision%deficit = remaining(mandatory,decision%available)
        decision%source = 'shared_headroom'
        if (decision%deficit > 0) then
            decision%source = 'reserve_shortfall'
            if (remaining(headroom,pending) < mandatory) decision%source = 'mandatory_shortfall'
        end if
    end function

end module memory_budget
