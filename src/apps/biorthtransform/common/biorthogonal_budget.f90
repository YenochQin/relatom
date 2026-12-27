! The source and target states can have different sets of rebuilding ranks.
! A state grant covers all its blocks, which use the same storage in sequence.
module biorthogonal_budget
    use iso_fortran_env, only: int64,error_unit
    use memory_budget, only: unknown,unlimited,invalid,checked_product,checked_add
    use memory_settings, only: memory_policy,read_memory_policy,auto_policy,memory_report_mode,observed_room
    use memory_snapshot, only: observation
    use biorthogonal_angular_cache, only: fail_cache_output
    implicit none (type,external)
    private
    public :: read_biorthogonal_budget,serial_budget,group_cost,report_budget

    type, public :: transfer_cost
        integer(int64) :: collect=invalid,scatter=invalid,output=invalid,peak=invalid
    end type
    type, public :: transfer_budget
        type(memory_policy) :: policy
        integer :: rank=0,side=0,rebuilders=1
        logical :: coordinated=.false.,detail=.false.
        integer(int64) :: grant=unknown,limit=unlimited
    contains
        procedure :: begin_block
    end type
contains
    pure function group_cost(records,span,batch,staged,remaining) result(cost)
        integer(int64), intent(in) :: records,span,batch,staged,remaining
        type(transfer_cost) :: cost
        integer(int64) :: histogram,weights

        if (min(records,span,batch,staged,remaining)<0 .or. remaining>staged) return
        if ((records==0) .neqv. (span==0)) return
        if (records>0 .and. batch==0) return
        histogram = checked_product(8_int64,span)
        weights = checked_product(8_int64,min(records,batch))
        cost%collect = checked_add(staged,checked_product(20_int64,records))
        cost%scatter = checked_add(remaining,checked_add(checked_product(28_int64,records),histogram))
        cost%output = checked_add(remaining,checked_add(checked_product(16_int64,records),weights))
        if (min(cost%collect,cost%scatter,cost%output)>=0) cost%peak = max(cost%collect,cost%scatter,cost%output)
    end function

    function read_biorthogonal_budget(side,rank) result(plan)
        integer, intent(in) :: side,rank
        type(transfer_budget) :: plan
        character(16) :: value
        integer :: status

        plan%side = side
        plan%rank = rank
        plan%policy = read_memory_policy("RELATOM_ANGULAR_SORT_MIB",.false.)
        plan%detail = memory_report_mode() == 2
        call get_environment_variable("RELATOM_BIORTH_BUDGET",value,status=status)
        if (status == 1) value = "legacy"
        if (status < 0 .or. (value /= "legacy" .and. value /= "coordinated")) &
            call fail_cache_output("RELATOM_BIORTH_BUDGET must be legacy or coordinated")
        plan%coordinated = value == "coordinated"
        if (plan%coordinated .and. plan%policy%mode /= auto_policy) &
            call fail_cache_output("Coordinated biorthogonal budget requires auto policy")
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
