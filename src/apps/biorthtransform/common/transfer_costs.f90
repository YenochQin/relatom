module transfer_costs
    use iso_fortran_env, only: int64
    use memory_budget, only: invalid, checked_product, checked_add
    implicit none (type, external)
    private
    public :: group_cost, plan_policy
    type, public :: transfer_cost
        integer(int64) :: collect=invalid,scatter=invalid,output=invalid,peak=invalid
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

    subroutine plan_policy(policy,coordinated)
        use application_config, only: cfg_text
        use memory_settings, only: memory_policy,read_memory_policy,auto_policy
        use biorthogonal_angular_cache, only: fail_cache_output
        type(memory_policy), intent(out) :: policy
        logical, intent(out) :: coordinated
        policy = read_memory_policy("RELATOM_ANGULAR_SORT_MIB",.false.)
        coordinated = cfg_text("budget","legacy")=="coordinated"
        if (coordinated.and.policy%mode/=auto_policy) &
            call fail_cache_output("Coordinated biorthogonal budget requires auto policy")
    end subroutine
end module transfer_costs
