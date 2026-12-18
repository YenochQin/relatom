! Byte counts are nonnegative. Keep missing observations out of arithmetic.
module memory_budget
    use iso_fortran_env, only: int64
    implicit none (type, external)
    private
    integer(int64), parameter, public :: unknown = -1, unlimited = -2, read_failed = -3, invalid = -4
    integer(int64), parameter, public :: mib = 1048576_int64
    public :: checked_add, checked_product, aligned_size, remaining, fits_count, scope_budget, sort_advice

    type, public :: memory_decision
        integer(int64) :: available = unknown, reserve = unknown, elastic = unknown, deficit = unknown
        character(32) :: source = 'unknown_headroom'
    end type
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

    ! I1 only: prospective sort ceiling before other objects' requirements are
    ! registered. Never divide a private address-space limit among local ranks.
    pure function sort_advice(host,cgroup,address,ranks,cap,scheduled) result(decision)
        integer(int64), intent(in) :: host,cgroup,address,cap
        integer, intent(in) :: ranks
        logical, optional, intent(in) :: scheduled
        type(memory_decision) :: decision
        integer(int64) :: shared
        if (ranks < 1) return
        if (.not. any([host,cgroup,address,cap] == 0)) then
            if (host < 0 .or. (cap < 0 .and. cap /= unlimited)) return
            if (cgroup < 0 .and. cgroup /= unlimited) return
            if (address < 0 .and. address /= unlimited) return
        end if
        shared = host
        if (cgroup >= 0 .and. (shared < 0 .or. cgroup <= shared)) shared = cgroup
        if (shared >= 0) then
            decision = scope_budget(shared,0_int64,0_int64)
            decision%elastic = decision%elastic/ranks
            decision%source = merge('cgroup','host  ',cgroup == shared)
        else
            ! A known zero still wins if other observations are missing.
            decision%elastic = huge(shared)
        end if
        if (address >= 0 .and. address/2 < decision%elastic) then
            decision%elastic = address/2
            decision%source = 'address_space'
        end if
        if (cap >= 0 .and. cap < decision%elastic) then
            decision%elastic = cap
            decision%source = 'rank_limit'
        end if
        ! An unenforced job quota cannot be inferred from free host memory.
        if (present(scheduled)) then
            if (scheduled .and. cgroup == unlimited .and. decision%elastic > 0) &
                decision = memory_decision(source="unverified_quota")
        end if
    end function
end module memory_budget
