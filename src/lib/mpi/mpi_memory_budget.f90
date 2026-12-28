! Collectives are confined to job-wide safe points. No rank borrows from another node.
module mpi_memory_budget
    use iso_fortran_env, only: int64, error_unit
    use mpi_f08
    use mpi_io_errors, only: fail_input_io_mpi
    use memory_budget, only: checked_add, remaining, scope_budget, memory_decision, unknown, unlimited
    use memory_snapshot, only: snapshot, group_identity, group_headroom, group_depth, group_usage, observation
    use memory_settings, only: memory_report_mode, report_snapshot, report_group, report_comparison, slurm_cache_share
    implicit none (type, external)
    private
    public :: coordinate_memory, open_memory_domain, close_memory_domain

    type, public :: memory_request
        integer(int64) :: mandatory = 0, pending = 0, demand = 0
        ! One shared allocation, charged to the domain leader's group.
        ! Each attaching rank includes the mapping in its own address demand.
        integer(int64) :: shared = 0, shared_pending = 0
        ! Opt in only for automatic sort and contraction caches. A missing
        ! quota observation must still reject all other requests.
        integer(int64) :: baseline = unknown
    end type
    type, public :: memory_grant
        integer(int64) :: elastic = unknown, deficit = 0, shared_free = unknown
        integer(int64) :: host_free = unknown, host_reserve = unknown
        integer :: owner = -1, members = 0
        logical :: job_ready = .false.
        character(32) :: source = 'unknown_headroom'
        character(24) :: scope = 'unknown'
    end type

    ! Portable integer wire layout; do not transmit Fortran derived-type padding.
    integer, parameter :: required=1, pending=2, demand=3, shared=4, shared_pending=5, address=6, &
        scheduled=7, root_visible=8, baseline=9, quota=10, fields=10
    integer, parameter :: legacy_membership=2, by_baseline=9
    integer, parameter :: grant=1, deficit=2, reason=3, group_free=4, scope=5, replies=5
    integer, parameter :: by_demand=1, by_host=2, by_group=3, by_address=4, missing=5, overflow=6, shortfall=7, reserve=8
    character(24), parameter :: names(*) = [character(24) :: 'rank_limit','host','cgroup','address_space', &
        'unknown_headroom','invalid_requirements','mandatory_shortfall','reserve_shortfall','slurm_baseline']
contains
    subroutine check(status)
        integer, intent(in) :: status
        if (status /= mpi_success) call fail_input_io_mpi(status,-1,'MPI memory coordination')
    end subroutine

    subroutine open_memory_domain(domain,mode,policy,cap,variant)
        type(mpi_comm), intent(out) :: domain
        integer, intent(out) :: mode
        integer, optional, intent(in) :: policy,variant
        integer(int64), optional, intent(in) :: cap
        integer :: status,rank
        integer(int64) :: settings(4),limits(8)
        mode = memory_report_mode()
        settings = [int(mode,int64),0_int64,unlimited,0_int64]
        if (present(policy)) settings(2) = policy
        if (present(cap)) settings(3) = cap
        if (present(variant)) settings(4) = variant
        call mpi_allreduce([settings,-settings],limits,8,mpi_integer8,mpi_max,mpi_comm_world,status)
        call check(status)
        if (any(limits(:4) /= -limits(5:))) call fail_input_io_mpi(0,-1,'Inconsistent memory settings across ranks')
        domain = mpi_comm_null
        if (mode == 0 .and. settings(2) == 0) return
        call mpi_comm_rank(mpi_comm_world,rank,status)
        call check(status)
        call mpi_comm_split_type(mpi_comm_world,mpi_comm_type_shared,rank,mpi_info_null,domain,status)
        call check(status)
    end subroutine

    subroutine close_memory_domain(domain)
        type(mpi_comm), intent(inout) :: domain
        integer :: status
        if (domain == mpi_comm_null) return
        call mpi_comm_free(domain,status)
        call check(status)
    end subroutine

    subroutine coordinate_memory(domain,data,identity,request,result,operation,block)
        type(mpi_comm), intent(in) :: domain
        type(snapshot), intent(in) :: data
        type(group_identity), intent(in) :: identity
        type(memory_request), intent(in) :: request
        type(memory_grant), intent(out) :: result
        character(*), optional, intent(in) :: operation
        integer, optional, intent(in) :: block
        integer :: status,rank,local,n,slots,mode
        integer(int64) :: packet(fields),reply(replies),global_deficit
        integer(int64), allocatable :: requests(:,:),answers(:,:)
        character(len(identity%member)), allocatable :: paths(:)
        character(len(identity%mount)) :: mount,hierarchy
        logical :: ready

        call mpi_allreduce(domain /= mpi_comm_null,ready,1,mpi_logical,mpi_land,mpi_comm_world,status)
        call check(status)
        if (.not. ready) then
            result%source = 'inactive_domain'
            return
        end if
        call mpi_comm_rank(mpi_comm_world,rank,status)
        call check(status)
        call mpi_comm_rank(domain,local,status)
        call check(status)
        call mpi_comm_size(domain,n,status)
        call check(status)
        result%members = n
        result%owner = rank
        call mpi_bcast(result%owner,1,mpi_integer,0,domain,status)
        call check(status)
        result%host_free = data%available
        call mpi_bcast(result%host_free,1,mpi_integer8,0,domain,status)
        call check(status)
        if (result%host_free >= 0) result%host_reserve = result%host_free-result%host_free/2
        hierarchy = identity%hierarchy
        call mpi_bcast(hierarchy,len(hierarchy),mpi_character,0,domain,status)
        call check(status)
        mount = identity%mount
        call mpi_bcast(mount,len(mount),mpi_character,0,domain,status)
        call check(status)
        slots = merge(n,1,local == 0)
        allocate(paths(slots),requests(fields,slots),answers(replies,slots),stat=status)
        if (status /= 0) call fail_input_io_mpi(status,-1,'Allocate node memory requests')
        packet = [request%mandatory,request%pending,request%demand,request%shared,request%shared_pending, &
            remaining(data%address_limit,data%virtual_size),merge(1_int64,0_int64,data%scheduled), &
            merge(1_int64,0_int64,identity%root_visible),request%baseline,data%quota]
        if (mount /= identity%mount .or. mount == '' .or. identity%hierarchy /= hierarchy) packet(root_visible) = unknown
        if (data%legacy_groups .and. data%scheduled .and. mount == '' .and. identity%mount == '') &
            packet(root_visible) = legacy_membership
        call mpi_gather(packet,fields,mpi_integer8,requests,fields,mpi_integer8,0,domain,status)
        call check(status)
        call mpi_gather(identity%member,len(paths),mpi_character,paths,len(paths),mpi_character,0,domain,status)
        call check(status)
        mode = 0
        if (present(operation) .and. present(block)) mode = memory_report_mode()
        if (local == 0) call plan_domain(data%available,trim(mount),paths,requests,answers,mode,rank,operation,block)
        call mpi_scatter(answers,replies,mpi_integer8,reply,replies,mpi_integer8,0,domain,status)
        call check(status)
        result%elastic = reply(grant)
        result%source = names(reply(reason))
        result%scope = names(reply(scope))
        result%shared_free = reply(group_free)
        ready = result%elastic >= 0 .and. reply(deficit) == 0
        if (result%shared_free == 0 .or. result%host_free == 0 .or. packet(address) == 0) result%elastic = 0
        call mpi_allreduce(ready,result%job_ready,1,mpi_logical,mpi_land,mpi_comm_world,status)
        call check(status)
        call mpi_allreduce(reply(deficit),global_deficit,1,mpi_integer8,mpi_max,mpi_comm_world,status)
        call check(status)
        result%deficit = global_deficit
        if (.not. result%job_ready .and. ready) then
            result%elastic = 0
            result%source = 'peer_not_ready'
        end if
        if (present(operation) .and. present(block)) then
            if (mode == 2) call report_snapshot(data,operation,rank,block)
            if (local == 0 .and. mode > 0) call report_domain(operation,block,data,requests,answers,result)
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

    subroutine plan_domain(host,mount,paths,requests,answers,mode,owner,operation,block)
        integer(int64), intent(in) :: host,requests(:,:)
        character(*), intent(in) :: mount,paths(:)
        integer(int64), intent(out) :: answers(:,:)
        integer, intent(in) :: mode,owner
        character(*), optional, intent(in) :: operation
        integer, optional, intent(in) :: block
        type(group_usage) :: level
        logical :: members(size(paths))
        integer(int64) :: free
        integer :: i,j,path_lengths(size(paths)),width
        answers(grant,:) = requests(demand,:)
        answers(deficit,:) = 0
        answers(reason,:) = by_demand
        answers(scope,:) = by_demand
        answers(group_free,:) = unlimited
        if (any(requests(required:shared_pending,:) < 0) .or. any(requests(shared,:) /= requests(shared,1)) .or. &
            any(requests(shared_pending,:) /= requests(shared_pending,1))) then
            answers(grant,:) = unknown
            answers(reason,:) = overflow
            return
        end if
        ! Fold the tree from leaves to root. A parent may only lower a
        ! child's max-min allocation, never spend another child's allowance.
        do i = 1,size(paths)
            members = .false.
            members(i) = .true.
            call constrain(requests(address,i),by_address)
        end do
        members = .true.
        if (any(requests(root_visible,:) < 0) .or. any(requests(root_visible,:) /= requests(root_visible,1))) then
            call constrain(unknown,by_group)
        else if (requests(root_visible,1) /= legacy_membership) then
            ! The last member visits a prefix after all descendants. Delimit components
            ! so that sibling subgroups such as task1 and task10 never overlap.
            path_lengths = len_trim(paths)
            do i = 1,size(paths)
                width = path_lengths(i)
                do
                    do j = 1,size(paths)
                        members(j) = path_lengths(j) >= width .and. paths(j)(:width) == paths(i)(:width)
                        if (members(j) .and. path_lengths(j) > width) members(j) = paths(j)(width+1:width+1) == '/'
                    end do
                    if (any(members(i+1:))) exit
                    free = group_headroom(mount//paths(i)(:width),width == 0 .and. requests(root_visible,1) == 1,level)
                    call constrain(free,by_group,paths(i)(:width))
                    if (width == 0) exit
                    width = scan(paths(i)(:width),'/',back=.true.)-1
                end do
            end do
        end if
        members = .true.
        call constrain(host,by_host)
    contains
        subroutine constrain(room,kind,prefix)
            integer(int64), intent(in) :: room
            integer, intent(in) :: kind
            character(*), optional, intent(in) :: prefix
            integer(int64) :: needed,committed,raw
            integer :: member,depth
            logical :: unconstrained

            unconstrained = room == unlimited .and. kind /= by_host
            if (unconstrained .and. mode /= 2) return
            needed = 0
            committed = 0
            if (members(1) .or. kind == by_address) then
                needed = requests(shared,1)
                committed = requests(shared_pending,1)
            end if
            do member = 1,size(members)
                if (.not. members(member)) cycle
                needed = checked_add(needed,requests(required,member))
                committed = checked_add(committed,requests(pending,member))
            end do
            if (mode == 2) then
                raw = room
                depth = 0
                if (present(prefix)) then
                    depth = group_depth(prefix)
                    if (level%hard /= unknown) raw = remaining(level%hard,level%current)
                    call report_group(level,operation,owner,block,depth,'node',count(members))
                end if
                call report_comparison(operation,block,owner,names(kind),findloc(members,.true.,dim=1)-1, &
                    count(members),depth,room,committed,needed,raw)
                if (kind == by_host .and. any(requests(scheduled,:) == 1)) &
                    call report_comparison(operation,block,owner,'slurm',0,size(members),0,unknown,committed,needed)
            end if
            if (.not. unconstrained) call apply_constraint(room,kind,members,requests,answers,committed,needed)
        end subroutine
    end subroutine

    pure subroutine apply_constraint(free,kind,members,requests,answers,committed,needed)
        integer(int64), intent(in) :: free,requests(:,:),committed,needed
        integer, intent(in) :: kind
        logical, intent(in) :: members(:)
        integer(int64), intent(inout) :: answers(:,:)
        type(memory_decision) :: budget
        integer :: i
        budget = scope_budget(free,committed,needed)
        do i = 1,size(members)
            if (.not. members(i)) cycle
            if (kind == by_group) then
                if (answers(group_free,i) == unlimited .or. free == 0 .or. &
                    (answers(group_free,i) > 0 .and. free < answers(group_free,i))) answers(group_free,i) = free
            end if
            if (budget%deficit > answers(deficit,i)) then
                answers(deficit,i) = budget%deficit
                answers(grant,i) = 0
                answers(reason,i) = merge(shortfall,reserve,budget%source == 'mandatory_shortfall')
                answers(scope,i) = kind
            else if (answers(deficit,i) == 0 .and. budget%elastic < 0) then
                answers(grant,i) = unknown
                answers(reason,i) = merge(overflow,missing,min(needed,committed) < 0)
                answers(scope,i) = kind
            end if
        end do
        if (budget%elastic < 0) return
        if (kind == by_host .and. any(requests(scheduled,:) == 1)) &
            call cap_unverified_job(budget%elastic,committed,needed,requests,answers)
        call water_fill(budget%elastic,kind,members,answers)
    end subroutine

    pure subroutine cap_unverified_job(elastic,committed,needed,requests,answers)
        integer(int64), intent(in) :: elastic,committed,needed,requests(:,:)
        integer(int64), intent(inout) :: answers(:,:)
        integer(int64) :: limit,ceiling
        integer :: i,n

        ! MPI PSS/RSS excludes other steps and unmapped file charges. Use
        ! the tightest reported quota only to reduce the fallback ceiling.
        n = size(requests,2)
        limit = unknown
        if (any(requests(quota,:) > 0)) limit = minval(requests(quota,:),mask=requests(quota,:) > 0)
        ceiling = min(elastic/n,slurm_cache_share(limit,committed,needed,n))
        do i = 1,n
            if (answers(group_free,i) /= unlimited) cycle
            if (requests(root_visible,i) == legacy_membership) answers(group_free,i) = unknown
            if (answers(deficit,i) > 0 .or. answers(grant,i) < 0) cycle
            if (requests(baseline,i) < 0) then
                answers(grant,i) = unknown
                answers(reason,i) = missing
                answers(scope,i) = by_group
            else if (elastic == 0) then
                answers(grant,i) = 0
                answers(reason,i) = by_host
                answers(scope,i) = by_host
            else if (answers(grant,i) > 0) then
                ! Unverified job headroom is distinct from a failed read.
                ! No redistribution of an idle rank's fallback share.
                answers(grant,i) = min(answers(grant,i),ceiling,requests(baseline,i))
                answers(reason,i) = by_baseline
                answers(scope,i) = missing
            end if
        end do
    end subroutine

    pure subroutine water_fill(elastic,kind,members,answers)
        integer(int64), intent(in) :: elastic
        integer, intent(in) :: kind
        logical, intent(in) :: members(:)
        integer(int64), intent(inout) :: answers(:,:)
        logical :: active(size(members)),saturated(size(members))
        integer(int64) :: left,share,extra,amount
        integer :: i,n

        left = elastic
        active = members .and. answers(grant,:) > 0
        do
            n = count(active)
            if (n == 0) return
            share = left/n
            saturated = active .and. answers(grant,:) <= share
            if (.not. any(saturated)) exit
            ! Only sum saturated grants: n*share <= left even for huge demands.
            left = left-sum(answers(grant,:),mask=saturated)
            active = active .and. .not. saturated
        end do
        ! Break indivisible byte ties in shared-communicator rank order.
        extra = mod(left,int(n,int64))
        do i = 1,size(members)
            if (.not. active(i)) cycle
            amount = share
            if (extra > 0) then
                amount = amount+1
                extra = extra-1
            end if
            if (amount >= answers(grant,i)) cycle
            answers(grant,i) = amount
            answers(reason,i) = kind
            answers(scope,i) = kind
        end do
    end subroutine
end module mpi_memory_budget
