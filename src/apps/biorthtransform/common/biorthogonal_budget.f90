! The source and target states can have different sets of rebuilding ranks.
! A state grant covers all its blocks, which use the same storage in sequence.
module biorthogonal_budget
    use iso_fortran_env, only: int64
    use memory_budget, only: unknown,unlimited
    use memory_settings, only: memory_policy,observed_room,growth_room
    use transfer_costs, only: transfer_cost, group_cost, plan_policy
    implicit none (type,external)
    private
    public :: transfer_cost,read_biorthogonal_budget,serial_budget,group_cost

    type, public :: transfer_budget
        type(memory_policy) :: policy
        integer :: rebuilders=1
        logical :: coordinated=.false.
        integer(int64) :: grant=unknown,limit=unlimited
    contains
        procedure :: begin_block
    end type
contains
    function read_biorthogonal_budget() result(plan)
        type(transfer_budget) :: plan
        call plan_policy(plan%policy,plan%coordinated)
    end function

    function serial_budget(hit) result(plan)
        logical, intent(in) :: hit
        type(transfer_budget) :: plan
        plan = read_biorthogonal_budget()
        if (hit) then
            plan%rebuilders = 0
            plan%grant = 0
        else if (plan%coordinated) then
            plan%grant = observed_room()
            if (plan%policy%cap /= unlimited) plan%grant = min(plan%policy%cap,plan%grant)
        end if
    end function

    subroutine begin_block(self)
        class(transfer_budget), intent(inout) :: self
        integer(int64) :: room

        self%limit = self%policy%cap
        if (.not. self%coordinated) return
        ! Recheck locally before staging. Released buffers cannot increase
        ! the state grant, and an unknown grant never authorizes new work.
        self%limit = max(0_int64,self%grant)
        if (self%policy%cap >= 0) self%limit = min(self%limit,self%policy%cap)
        if (self%limit == 0) return
        room = growth_room(pressure=.true.,shared_ranks=self%rebuilders)
        if (room >= 0) self%limit = min(self%limit,room)
    end subroutine
end module biorthogonal_budget
