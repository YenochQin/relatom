! Job-wide collectives are confined to safe points. Only the leader visits shared limits.
module mpi_memory_domain
    use iso_fortran_env, only: int64
    use mpi_f08
    use mpi_io_errors, only: fail_input_io_mpi
    use memory_settings, only: slurm_cache_share
    use memory_budget, only: checked_add, remaining, scope_budget, unknown, unlimited
    use memory_resources, only: resource_limits, group_identity
    use mpi_memory_constraints
    use mpi_grant_layout, only: replies, grant_source, rejection
    implicit none (type, external)
    private
    public :: check, open_domain, close_memory_domain, begin_domain, gather_domain, distribute_grants
    public :: start_plan, next_constraint, sum_requirements, apply_constraint

    type, public :: domain_table
        integer :: local, n
        integer(int64) :: host, address_limit, reply(replies)
        integer(int64), allocatable :: requests(:,:), answers(:,:)
        character(4096) :: mount
        character(4096), allocatable :: paths(:)
    end type

    type, public :: constraint_cursor
        integer :: stage = by_address, member = 1, width = -1
        integer, allocatable :: lengths(:)
        logical, allocatable :: members(:)
    end type
contains
    subroutine check(status)
        integer, intent(in) :: status
        if (status /= mpi_success) call fail_input_io_mpi(status,-1,'MPI memory coordination')
    end subroutine

    subroutine open_domain(domain,settings,active)
        type(mpi_comm), intent(out) :: domain
        integer(int64), intent(in) :: settings(:)
        logical, intent(in) :: active
        integer :: status,rank
        integer(int64) :: limits(2*size(settings))
        call mpi_allreduce([settings,-settings],limits,size(limits),mpi_integer8,mpi_max,mpi_comm_world,status)
        call check(status)
        if (any(limits(:size(settings)) /= -limits(size(settings)+1:))) &
            call fail_input_io_mpi(0,-1,'Inconsistent memory settings across ranks')
        domain = mpi_comm_null
        if (.not. active) return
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

    logical function begin_domain(domain,table,result) result(ready)
        type(mpi_comm), intent(in) :: domain
        type(domain_table), intent(out) :: table
        type(allocation_result), intent(out) :: result
        integer :: status
        call mpi_allreduce(domain /= mpi_comm_null,ready,1,mpi_logical,mpi_land,mpi_comm_world,status)
        call check(status)
        if (.not. ready) then
            result%source = 'inactive_domain'
            return
        end if
        call mpi_comm_rank(domain,table%local,status)
        call check(status)
        call mpi_comm_size(domain,table%n,status)
        call check(status)
    end function

    subroutine gather_domain(domain,data,identity,request,table,result)
        type(mpi_comm), intent(in) :: domain
        type(resource_limits), intent(in) :: data
        type(group_identity), intent(in) :: identity
        type(memory_request), intent(in) :: request
        type(domain_table), intent(inout) :: table
        type(allocation_result), intent(inout) :: result
        integer :: status,slots
        integer(int64) :: packet(fields)
        character(len(identity%mount)) :: hierarchy
        result%host_free = data%available
        call mpi_bcast(result%host_free,1,mpi_integer8,0,domain,status)
        call check(status)
        hierarchy = identity%hierarchy
        call mpi_bcast(hierarchy,len(hierarchy),mpi_character,0,domain,status)
        call check(status)
        table%mount = identity%mount
        call mpi_bcast(table%mount,len(table%mount),mpi_character,0,domain,status)
        call check(status)
        slots = merge(table%n,1,table%local == 0)
        allocate(table%paths(slots),table%requests(fields,slots),table%answers(replies,slots),stat=status)
        if (status /= 0) call fail_input_io_mpi(status,-1,'Allocate node memory requests')
        packet = [request%mandatory,request%pending,request%demand,request%shared,request%shared_pending, &
            remaining(data%address_limit,data%virtual_size),merge(1_int64,0_int64,data%scheduled), &
            merge(1_int64,0_int64,identity%root_visible),request%baseline,data%quota]
        if (table%mount /= identity%mount .or. table%mount == '' .or. identity%hierarchy /= hierarchy) &
            packet(root_visible) = unknown
        if (data%legacy_groups .and. data%scheduled .and. table%mount == '' .and. identity%mount == '') &
            packet(root_visible) = legacy_membership
        call mpi_gather(packet,fields,mpi_integer8,table%requests,fields,mpi_integer8,0,domain,status)
        call check(status)
        call mpi_gather(identity%member,len(table%paths),mpi_character,table%paths,len(table%paths),mpi_character,0,domain,status)
        call check(status)
        table%host = result%host_free
        table%address_limit = packet(address)
    end subroutine

    subroutine distribute_grants(domain,table,result)
        type(mpi_comm), intent(in) :: domain
        type(domain_table), intent(inout) :: table
        type(allocation_result), intent(inout) :: result
        integer :: status
        integer(int64) :: global_deficit
        logical :: ready
        call mpi_scatter(table%answers,replies,mpi_integer8,table%reply,replies,mpi_integer8,0,domain,status)
        call check(status)
        result%elastic = table%reply(grant)
        result%source = names(table%reply(reason))
        result%shared_free = table%reply(group_free)
        ready = result%elastic >= 0 .and. table%reply(deficit) == 0
        if (result%shared_free == 0 .or. result%host_free == 0 .or. table%address_limit == 0) result%elastic = 0
        call mpi_allreduce(ready,result%job_ready,1,mpi_logical,mpi_land,mpi_comm_world,status)
        call check(status)
        call mpi_allreduce(table%reply(deficit),global_deficit,1,mpi_integer8,mpi_max,mpi_comm_world,status)
        call check(status)
        result%deficit = global_deficit
        if (.not. result%job_ready .and. ready) then
            result%elastic = 0
            result%source = 'peer_not_ready'
        end if
    end subroutine

    logical function start_plan(table,cursor) result(valid)
        type(domain_table), intent(inout) :: table
        type(constraint_cursor), intent(out) :: cursor
        integer :: status
        valid = .false.
        associate(answers => table%answers, requests => table%requests)
            answers(grant,:) = requests(demand,:)
            answers(deficit,:) = 0
            answers(reason:,:) = spread(grant_source(by_demand),2,table%n)
            answers(group_free,:) = unlimited
            if (any(requests(required:shared_pending,:) < 0) .or. any(requests(shared,:) /= requests(shared,1)) .or. &
                any(requests(shared_pending,:) /= requests(shared_pending,1))) then
                answers(grant,:) = unknown
                answers(reason,:) = overflow
                return
            end if
        end associate
        allocate(cursor%members(table%n),cursor%lengths(table%n),stat=status)
        if (status/=0) call fail_input_io_mpi(status,-1,"Allocate node constraint cursor")
        cursor%lengths = len_trim(table%paths)
        valid = .true.
    end function

    ! Visit each address limit, then fold the cgroup tree from leaves to
    ! root. A parent can only reduce the grants already made to its children.
    logical function next_constraint(table,cursor,kind,room) result(found)
        type(domain_table), intent(in) :: table
        type(constraint_cursor), intent(inout) :: cursor
        integer, intent(out) :: kind
        integer(int64), intent(out) :: room
        integer :: i,j,width
        found = .true.
        room = unknown
        associate(paths => table%paths, requests => table%requests, members => cursor%members)
            if (cursor%stage == by_address) then
                if (cursor%member <= table%n) then
                    kind = by_address
                    members = .false.
                    members(cursor%member) = .true.
                    room = requests(address,cursor%member)
                    cursor%member = cursor%member+1
                    return
                end if
                cursor%member = 1
                cursor%stage = by_group
                if (any(requests(root_visible,:) < 0) .or. any(requests(root_visible,:) /= requests(root_visible,1))) then
                    kind = by_group
                    members = .true.
                    cursor%stage = by_host
                    return
                end if
                if (requests(root_visible,1) == legacy_membership) cursor%stage = by_host
            end if
            if (cursor%stage == by_group) then
                kind = by_group
                do while (cursor%member <= table%n)
                    i = cursor%member
                    width = cursor%lengths(i)
                    if (cursor%width == 0) width = -1
                    if (cursor%width > 0) width = scan(paths(i)(:cursor%width),'/',back=.true.)-1
                    if (width >= 0) then
                        ! Compare complete path components. Only the last
                        ! member of a scope charges its shared allocation.
                        do j = 1,table%n
                            members(j) = cursor%lengths(j) >= width .and. paths(j)(:width) == paths(i)(:width)
                            if (members(j) .and. cursor%lengths(j) > width) members(j) = paths(j)(width+1:width+1) == '/'
                        end do
                        if (.not. any(members(i+1:))) then
                            cursor%width = width
                            return
                        end if
                    end if
                    cursor%member = i+1
                    cursor%width = -1
                end do
                cursor%stage = by_host
            end if
            if (cursor%stage == by_host) then
                kind = by_host
                room = table%host
                members = .true.
                cursor%stage = 0
                return
            end if
        end associate
        found = .false.
    end function

    pure subroutine sum_requirements(requests,members,kind,limit)
        integer(int64), intent(in) :: requests(:,:)
        logical, intent(in) :: members(:)
        integer, intent(in) :: kind
        type(memory_constraint), intent(out) :: limit
        integer :: member
        limit%kind = kind
        limit%needed = 0
        limit%committed = 0
        if (members(1) .or. kind == by_address) then
            limit%needed = requests(shared,1)
            limit%committed = requests(shared_pending,1)
        end if
        do member = 1,size(members)
            if (.not. members(member)) cycle
            limit%needed = checked_add(limit%needed,requests(required,member))
            limit%committed = checked_add(limit%committed,requests(pending,member))
        end do
    end subroutine

    pure subroutine apply_constraint(free,limit,members,requests,answers)
        integer(int64), intent(in) :: free,requests(:,:)
        type(memory_constraint), intent(inout) :: limit
        logical, intent(in) :: members(:)
        integer(int64), intent(inout) :: answers(:,:)
        integer :: i
        limit%budget = scope_budget(free,limit%committed,limit%needed)
        do i = 1,size(members)
            if (.not. members(i)) cycle
            if (limit%kind == by_group) then
                if (answers(group_free,i) == unlimited .or. free == 0 .or. &
                    (answers(group_free,i) > 0 .and. free < answers(group_free,i))) answers(group_free,i) = free
            end if
            if (limit%budget%deficit > answers(deficit,i)) then
                answers(deficit,i) = limit%budget%deficit
                answers(grant,i) = 0
                answers(reason:,i) = rejection(limit)
            else if (answers(deficit,i) == 0 .and. limit%budget%elastic < 0) then
                answers(grant,i) = unknown
                answers(reason:,i) = rejection(limit)
            end if
        end do
        if (limit%budget%elastic < 0) return
        if (limit%kind == by_host .and. any(requests(scheduled,:) == 1)) &
            call cap_unverified_job(limit%budget%elastic,limit%committed,limit%needed,requests,answers)
        call water_fill(limit%budget%elastic,limit%kind,members,answers)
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
                answers(reason:,i) = grant_source(missing)
            else if (elastic == 0) then
                answers(grant,i) = 0
                answers(reason:,i) = grant_source(by_host)
            else if (answers(grant,i) > 0) then
                ! Unverified job headroom is distinct from a failed read.
                ! No redistribution of an idle rank's fallback share.
                answers(grant,i) = min(answers(grant,i),ceiling,requests(baseline,i))
                answers(reason:,i) = grant_source(by_baseline)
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
            answers(reason:,i) = grant_source(kind)
        end do
    end subroutine
end module mpi_memory_domain
