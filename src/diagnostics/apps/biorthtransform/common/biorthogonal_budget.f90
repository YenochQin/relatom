! The source and target states can have different sets of rebuilding ranks.
! A state grant covers all its blocks, which use the same storage in sequence.
module biorthogonal_budget
    use iso_fortran_env, only: int64,error_unit
    use memory_budget, only: unknown,unlimited
    use memory_settings, only: memory_policy,memory_report_mode,observed_room
    use memory_snapshot, only: observation
    use transfer_costs, only: transfer_cost, group_cost, plan_policy
    implicit none (type,external)
    private
    public :: transfer_cost,read_biorthogonal_budget,serial_budget,group_cost,report_budget

    type, public :: transfer_budget
        type(memory_policy) :: policy
        integer :: rank=0,side=0,rebuilders=1
        logical :: coordinated=.false.,detail=.false.
        integer(int64) :: grant=unknown,limit=unlimited
    contains
        procedure :: begin_block
    end type
contains
    function read_biorthogonal_budget(side,rank) result(plan)
        integer, intent(in) :: side,rank
        type(transfer_budget) :: plan
        plan%side = side
        plan%rank = rank
        call plan_policy(plan%policy,plan%coordinated)
        plan%detail = memory_report_mode() == 2
    end function

    function serial_budget(side,hit) result(plan)
        integer, intent(in) :: side
        logical, intent(in) :: hit
        type(transfer_budget) :: plan
        plan = read_biorthogonal_budget(side,0)
        if (hit) then
            plan%rebuilders = 0
            plan%grant = 0
        else if (plan%coordinated .or. plan%detail) then
            plan%grant = observed_room(operation="biorth",block=side)
            if (plan%policy%cap /= unlimited) plan%grant = min(plan%policy%cap,plan%grant)
        end if
        call report_budget(plan,hit)
    end function

    subroutine report_budget(plan,hit)
        type(transfer_budget), intent(in) :: plan
        logical, intent(in) :: hit
        if (.not. plan%detail) return
        write(error_unit,'(*(g0))') "biorth budget rank=",plan%rank," side=",plan%side," hit=",hit, &
            " rebuilders=",plan%rebuilders," coordinated=",plan%coordinated, &
            " grant_B=",trim(observation(plan%grant))," cap_B=",trim(observation(plan%policy%cap))
    end subroutine

    subroutine begin_block(self,prefix)
        class(transfer_budget), intent(inout) :: self
        character(*), optional, intent(in) :: prefix
        integer(int64) :: room

        self%limit = self%policy%cap
        if (.not. self%coordinated) return
        ! Recheck locally before staging. Released buffers cannot increase
        ! the state grant, and an unknown grant never authorizes new work.
        self%limit = max(0_int64,self%grant)
        if (self%policy%cap >= 0) self%limit = min(self%limit,self%policy%cap)
        if (self%limit == 0) return
        room = observed_room(pressure=.true.,shared_ranks=self%rebuilders,prefix=prefix)
        if (room >= 0) self%limit = min(self%limit,room)
    end subroutine
end module biorthogonal_budget
