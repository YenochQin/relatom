module mpi_memory_budget
    use iso_fortran_env, only: int64
    use memory_settings, only: validate_memory_options, report_policy
    use memory_budget, only: unlimited
    use memory_snapshot, only: snapshot, group_headroom
    use mpi_memory_constraints, only: memory_grant => allocation_result
    use mpi_f08
    use memory_resources, only: group_identity
    use mpi_memory_constraints
    use mpi_memory_domain
    implicit none (type, external)
    private
    public :: open_cache_domain
    public :: memory_grant, memory_request, coordinate_memory, open_memory_domain, close_memory_domain
contains
    subroutine open_memory_domain(domain,policy,cap)
        type(mpi_comm), intent(out) :: domain
        integer, intent(in) :: policy
        integer(int64), intent(in) :: cap
        call validate_memory_options()
        call open_domain(domain,[int(policy,int64),cap],policy /= report_policy)
    end subroutine

    ! Cache variants must agree even when local ranks have different workloads.
    subroutine open_cache_domain(domain,policy,cap,variant)
        type(mpi_comm), intent(out) :: domain
        integer, intent(in) :: policy,variant
        integer(int64), intent(in) :: cap
        call validate_memory_options()
        call open_domain(domain,[int(policy,int64),cap,int(variant,int64)],policy /= report_policy)
    end subroutine

    subroutine coordinate_memory(domain,data,identity,request,result)
        type(mpi_comm), intent(in) :: domain
        type(snapshot), intent(in) :: data
        type(group_identity), intent(in) :: identity
        type(memory_request), intent(in) :: request
        type(memory_grant), intent(out) :: result
        type(domain_table) :: table

        if (.not. begin_domain(domain,table,result)) return
        call gather_domain(domain,data,identity,request,table,result)
        if (table%local == 0) call plan_domain(table)
        call distribute_grants(domain,table,result)
    end subroutine

    subroutine plan_domain(table)
        type(domain_table), intent(inout) :: table
        type(constraint_cursor) :: cursor
        type(memory_constraint) :: limit
        integer :: kind
        integer(int64) :: room
        if (.not. start_plan(table,cursor)) return
        do while (next_constraint(table,cursor,kind,room))
            if (kind == by_group .and. cursor%width >= 0) then
                room = group_headroom(trim(table%mount)//table%paths(cursor%member)(:cursor%width), &
                    cursor%width == 0 .and. table%requests(root_visible,1) == 1)
            end if
            if (room == unlimited .and. kind /= by_host) cycle
            call sum_requirements(table%requests,cursor%members,kind,limit)
            call apply_constraint(room,limit,cursor%members,table%requests,table%answers)
        end do
    end subroutine
end module mpi_memory_budget
