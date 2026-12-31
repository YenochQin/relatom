module mpi_memory_budget
    use iso_fortran_env, only: int64, error_unit
    use memory_budget, only: unknown, unlimited, checked_add, remaining
    use memory_snapshot, only: snapshot, group_headroom, group_usage, observation, group_depth
    use memory_settings, only: memory_report_mode, report_snapshot, report_group, report_comparison
    use mpi_grant_layout, only: scope
    use mpi_f08
    use memory_resources, only: group_identity
    use mpi_memory_constraints
    use mpi_memory_domain
    implicit none (type, external)
    private
    public :: memory_grant, memory_request, coordinate_memory, open_memory_domain, close_memory_domain

    type, extends(allocation_result) :: memory_grant
        integer(int64) :: host_reserve = unknown
        integer :: owner = -1, members = 0
        character(24) :: scope = 'unknown'
    end type

contains
    subroutine open_memory_domain(domain,mode,policy,cap,variant)
        integer, optional, intent(out) :: mode
        integer, optional, intent(in) :: policy,variant
        integer(int64), optional, intent(in) :: cap
        integer(int64) :: settings(4)
        type(mpi_comm), intent(out) :: domain
        logical :: active
        settings = [int(memory_report_mode(),int64),0_int64,unlimited,0_int64]
        if (present(mode)) mode = int(settings(1))
        if (present(policy)) settings(2) = policy
        if (present(cap)) settings(3) = cap
        if (present(variant)) settings(4) = variant
        active = any(settings(:2) /= 0)
        call open_domain(domain,settings,active)
    end subroutine

    subroutine coordinate_memory(domain,data,identity,request,result,operation,block)
        type(mpi_comm), intent(in) :: domain
        type(snapshot), intent(in) :: data
        type(group_identity), intent(in) :: identity
        type(memory_request), intent(in) :: request
        type(memory_grant), intent(out) :: result
        character(*), optional, intent(in) :: operation
        integer, optional, intent(in) :: block
        type(domain_table) :: table
        integer :: status,rank,mode

        if (.not. begin_domain(domain,table,result%allocation_result)) return
        call mpi_comm_rank(mpi_comm_world,rank,status)
        call check(status)
        result%members = table%n
        result%owner = rank
        call mpi_bcast(result%owner,1,mpi_integer,0,domain,status)
        call check(status)
        call gather_domain(domain,data%resource_limits,identity,request,table,result%allocation_result)
        if (result%host_free >= 0) result%host_reserve = result%host_free-result%host_free/2
        mode = 0
        if (present(operation) .and. present(block)) mode = memory_report_mode()
        if (table%local == 0) call plan_domain(table,mode,rank,operation,block)
        call distribute_grants(domain,table,result%allocation_result)
        result%scope = names(table%reply(scope))
        if (present(operation) .and. present(block)) then
            if (mode == 2) call report_snapshot(data,operation,rank,block)
            if (table%local == 0 .and. mode > 0) call report_domain(operation,block,data,table%requests,table%answers,result)
        end if
    end subroutine

    ! Use the already gathered member table. No extra collective, and no
    ! per-rank summation of replicated node headroom or shared mappings.
    subroutine report_domain(operation,block,data,requests,answers,result)
        character(*), intent(in) :: operation
        integer, intent(in) :: block
        type(snapshot), intent(in) :: data
        integer(int64), intent(in) :: requests(:,:),answers(:,:)
        type(memory_grant), intent(in) :: result
        integer(int64) :: mandatory,elastic,group_min
        integer :: i,bottleneck
        character(24) :: source,limiter
        mandatory = requests(shared,1)
        elastic = 0
        group_min = unlimited
        do i = 1,result%members
            mandatory = checked_add(mandatory,requests(required,i))
            elastic = checked_add(elastic,answers(grant,i))
            if (answers(group_free,i) == unlimited) cycle
            if (group_min == unlimited .or. answers(group_free,i) == 0 .or. &
                (group_min > 0 .and. answers(group_free,i) < group_min)) group_min = answers(group_free,i)
        end do
        bottleneck = minloc(answers(grant,:),dim=1)
        if (any(answers(deficit,:) > 0)) bottleneck = maxloc(answers(deficit,:),dim=1)
        source = names(answers(reason,bottleneck))
        limiter = names(answers(scope,bottleneck))
        if (result%job_ready) then
            if (any(answers(scope,:) /= answers(scope,bottleneck))) limiter = 'mixed'
            if (any(answers(reason,:) /= answers(reason,bottleneck))) source = 'mixed'
        else
            elastic = unknown
            if (all(answers(grant,:) >= 0) .and. all(answers(deficit,:) == 0)) source = 'peer_not_ready'
        end if
        write(error_unit,'(*(g0))') 'memory stage=node operation=',trim(operation),' block=',block, &
            ' owner=',result%owner,' local_ranks=',result%members,' ready=',result%job_ready, &
            ' host_B=',trim(observation(result%host_free)),' reserve_B=',trim(observation(result%host_reserve)), &
            ' min_cgroup_B=',trim(observation(group_min)),' slurm_quota_B=',trim(observation(data%quota)), &
            ' slurm_scope=',trim(data%quota_scope),' mandatory_B=',trim(observation(mandatory)), &
            ' elastic_B=',trim(observation(elastic)),' job_max_deficit_B=',result%deficit, &
            ' source=',trim(source),' scope=',trim(limiter)
    end subroutine

    subroutine plan_domain(table,mode,owner,operation,block)
        type(domain_table), intent(inout) :: table
        integer, intent(in) :: mode,owner
        character(*), optional, intent(in) :: operation
        integer, optional, intent(in) :: block
        type(group_usage) :: level
        type(constraint_cursor) :: cursor
        type(memory_constraint) :: limit
        integer(int64) :: room,raw
        integer :: kind,depth,n
        logical :: grouped,unconstrained

        if (.not. start_plan(table,cursor)) return
        do while (next_constraint(table,cursor,kind,room))
            grouped = kind == by_group .and. cursor%width >= 0
            if (grouped) then
                room = group_headroom(trim(table%mount)//table%paths(cursor%member)(:cursor%width), &
                    cursor%width == 0 .and. table%requests(root_visible,1) == 1,level)
            end if
            unconstrained = room == unlimited .and. kind /= by_host
            if (unconstrained .and. mode /= 2) cycle
            call sum_requirements(table%requests,cursor%members,kind,limit)
            if (mode == 2) then
                n = count(cursor%members)
                raw = room
                depth = 0
                if (grouped) then
                    depth = group_depth(table%paths(cursor%member)(:cursor%width))
                    if (level%hard /= unknown) raw = remaining(level%hard,level%current)
                    call report_group(level,operation,owner,block,depth,'node',n)
                end if
                call report_comparison(operation,block,owner,names(kind),findloc(cursor%members,.true.,dim=1)-1, &
                    n,depth,room,limit%committed,limit%needed,raw)
                if (kind == by_host .and. any(table%requests(scheduled,:) == 1)) &
                    call report_comparison(operation,block,owner,'slurm',0,n,0,unknown,limit%committed,limit%needed)
            end if
            if (.not. unconstrained) call apply_constraint(room,limit,cursor%members,table%requests,table%answers)
        end do
    end subroutine
end module mpi_memory_budget
