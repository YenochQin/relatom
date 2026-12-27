! Single-node shared adjacency and rank-private ordered traversal.
module isotope_direct_rows
    use iso_fortran_env, only: int64, real64, error_unit
    use iso_c_binding, only: c_ptr, c_f_pointer, c_associated
    use mpi_f08
    use mpi_io_errors, only: fail_input_io_mpi
    use mpi_state, only: mpi_rank, mpi_process_count
    use mpi_memory_budget, only: coordinate_memory, open_memory_domain, close_memory_domain, memory_request, memory_grant
    use memory_snapshot, only: snapshot, group_identity, sample_memory, observation
    use memory_settings, only: memory_policy, read_memory_policy, auto_policy
    use memory_budget, only: unlimited, checked_product, checked_add
    use selected_level_indices, only: active_level_count
    use csf_quantum_queries, only: csf_total_j_code, csf_parity_code
    use isotope_pair_filter, only: screen_isotope_pair, occupation_change, one_body
    use isotope_group_index, only: group_builder, group_table, heap_entry, integer_bytes, index_layout
    implicit none (type, external)
    private
    public :: direct_rows,publication_request

    type :: direct_rows
        private
        type(mpi_win) :: window = mpi_win_null
        type(group_table) :: table
        type(heap_entry), allocatable :: heap(:)
        integer :: used, column, last_row, order, cursor, j_code, parity
        logical :: diagonal, check_symmetry
        integer :: report = 0
        logical :: traversing = .false.
        integer(int64) :: visits(2) = 0
    contains
        procedure :: initialize
        procedure :: indexed
        procedure :: begin_column
        procedure :: next
        procedure :: release
        procedure, private :: sift_down
    end type
contains
    ! The shared allocation is charged on the leader's ancestor path by
    ! coordinate_memory, and as a mapping in each process address space.
    pure function publication_request(angular,words,degree) result(request)
        integer(int64), intent(in) :: angular
        integer, intent(in) :: words,degree
        type(memory_request) :: request
        integer(int64) :: heap
        request%shared = checked_product(int(words,int64),int(integer_bytes,int64))
        heap = checked_product(int(degree,int64),storage_size(heap_entry(0,0),kind=int64)/8)
        request%mandatory = checked_add(angular,heap)
    end function

    logical function indexed(rows)
        class(direct_rows), intent(in) :: rows
        indexed = allocated(rows%heap)
    end function

    ! The old share test remains the default. All ranks agree on the
    ! experiment and operator mask before any index-dependent collective.
    subroutine initialize(rows,need_one,need_sms,prefix)
        class(direct_rows), intent(inout) :: rows
        logical, intent(in) :: need_one,need_sms
        character(*), optional, intent(in) :: prefix
        type(index_layout) :: cost
        character(16) :: accounting
        character(32) :: reason
        logical :: shared_budget,eligible
        integer(int64) :: construction_limit,publication_deficit
        integer :: settings,windows
        type(memory_policy) :: policy
        type(memory_request) :: request
        type(memory_grant) :: grant
        type(snapshot) :: data
        type(group_identity) :: identity
        type(mpi_comm) :: domain
        type(group_builder) :: builder
        integer :: status, ranks, sizes(3), disp, variant
        character(2) :: method
        integer(int64) :: budget, local_limit, heap_bytes, peak, started, finished, rate
        integer(mpi_address_kind) :: bytes, mapped, model
        integer, pointer, contiguous :: storage(:)
        type(c_ptr) :: base
        logical :: ok, ready, present_model

        rows%traversing = .true.
        rows%visits = 0
        call system_clock(started,rate)
        policy = read_memory_policy('RELATOM_ISOTOPE_INDEX_MIB',allow_zero=.true.)
        call get_environment_variable('RELATOM_ISOTOPE_INDEX',method,status=status)
        if (status == 1) method = 'd1'
        if (status < 0 .or. (method /= 'd1' .and. method /= 'd2')) &
            call fail_input_io_mpi(0,-1,'RELATOM_ISOTOPE_INDEX must be d1 or d2')
        variant = merge(2,1,method == 'd2')
        call get_environment_variable("RELATOM_ISOTOPE_INDEX_BUDGET",accounting,status=status)
        if (status == 1) accounting = "legacy"
        if (status < 0 .or. (accounting /= "legacy" .and. accounting /= "shared")) &
            call fail_input_io_mpi(0,-1,"RELATOM_ISOTOPE_INDEX_BUDGET must be legacy or shared")
        shared_budget = accounting == "shared"
        settings = variant+merge(4,0,shared_budget)+merge(8,0,need_one)+merge(16,0,need_sms)
        call open_memory_domain(domain,rows%report,policy%mode,policy%cap,settings)
        if (shared_budget .and. policy%mode /= auto_policy) &
            call fail_input_io_mpi(0,-1,"Shared isotope index budget requires auto policy")
        if (domain == mpi_comm_null) return
        call mpi_comm_size(domain,ranks,status)
        if (status /= mpi_success) call fail_input_io_mpi(status,-1,"Isotope index domain")
        if (ranks /= mpi_process_count .or. policy%cap == 0) then
            if (rows%report == 2 .and. mpi_rank == 0) write(error_unit,'(*(g0))') &
                "isotope layout budget=",trim(accounting)," method=",method," ranks=",mpi_process_count, &
                " active=F reason=",trim(merge("explicit_zero","domain_split ",policy%cap == 0))
            call close_memory_domain(domain)
            return
        end if
        call sample_memory(data,prefix=prefix,detail=rows%report == 2,identity=identity)
        ! Initial angular buffer and per-level SMS products remain to be allocated.
        request%mandatory = 10_int64*(6*integer_bytes+storage_size(0.0_real64)/8)
        if (need_sms) request%mandatory = request%mandatory + int(active_level_count,int64)*storage_size(0.0_real64)/8
        request%demand = huge(0_int64)
        call coordinate_memory(domain,data,identity,request,grant,'isotope-index',0)
        local_limit = merge(grant%elastic,0_int64,grant%job_ready)
        ! Conservatively fit the full mapping in every rank's share. The leader
        ! also covers construction, including simultaneous old and new buffers.
        call mpi_allreduce(local_limit,budget,1,mpi_integer8,mpi_min,domain,status)
        if (status /= mpi_success) call fail_input_io_mpi(status,-1,"Agree isotope index limit")
        if (policy%cap /= unlimited) budget = min(budget,policy%cap)
        ! Only rank zero allocates the builder. This second request replaces
        ! its comparison allowance. It does not add the two grants.
        construction_limit = budget
        if (shared_budget) then
            request%demand = merge(huge(0_int64),0_int64,mpi_rank == 0)
            call sample_memory(data,prefix=prefix,detail=rows%report == 2,identity=identity)
            call coordinate_memory(domain,data,identity,request,grant,"isotope-build",0)
            construction_limit = merge(grant%elastic,0_int64,grant%job_ready)
            if (policy%cap /= unlimited) construction_limit = min(construction_limit,policy%cap)
        end if
        reason = "no_grant"
        sizes = 0
        peak = 0
        eligible = .false.
        publication_deficit = 0
        if (mpi_rank == 0 .and. construction_limit > 0) then
            reason = "no_complete_index"
            call builder%build(need_one,need_sms,construction_limit,use_deletions=variant == 2)
            cost = builder%layout(ranks)
            heap_bytes = int(builder%max_degree,int64)*(storage_size(heap_entry(0,0))/8)
            peak = checked_add(builder%peak,checked_product(int(ranks,int64),heap_bytes))
            if (builder%words > 0 .and. cost%peak > 0) then
                reason = "over_limit"
                eligible = policy%cap == unlimited .or. cost%peak <= policy%cap
                if (.not. shared_budget) eligible = peak > 0 .and. peak <= budget
                if (eligible) sizes = [builder%groups,int(builder%words),builder%max_degree]
            end if
        end if
        call mpi_bcast(sizes,3,mpi_integer,0,domain,status)
        if (status /= mpi_success) call fail_input_io_mpi(status,-1,"Broadcast isotope index layout")
        if (sizes(1) > 0 .and. shared_budget) then
            ! The new snapshot already includes the live root builder. Only
            ! the shared table, one private heap per rank and the original
            ! angular buffer commitment are still outstanding. The domain
            ! charges the table once and checks every address-space mapping.
            request = publication_request(request%mandatory,sizes(2),sizes(3))
            call sample_memory(data,prefix=prefix,detail=rows%report == 2,identity=identity)
            call coordinate_memory(domain,data,identity,request,grant,"isotope-publish",0)
            publication_deficit = grant%deficit
            if (.not. grant%job_ready) then
                reason = "publication_denied"
                sizes = 0
            end if
        end if
        if (sizes(1) > 0) then
            reason = "heap_allocation"
            allocate(rows%heap(sizes(3)),stat=status)
            ok = status == 0
            call mpi_allreduce(ok,ready,1,mpi_logical,mpi_land,domain,status)
            if (status /= mpi_success) call fail_input_io_mpi(status,-1,"Agree isotope heap allocation")
            if (ready) then
                reason = "window_unavailable"
                bytes = int(sizes(2),mpi_address_kind)*integer_bytes
                call mpi_comm_set_errhandler(domain,mpi_errors_return)
                call mpi_win_allocate_shared(merge(bytes,0_mpi_address_kind,mpi_rank == 0),integer_bytes, &
                    mpi_info_null,domain,base,rows%window,status)
                ok = status == mpi_success
                if (ok) then
                    call mpi_win_set_errhandler(rows%window,mpi_errors_return)
                    call mpi_win_get_attr(rows%window,mpi_win_model,model,present_model,status)
                    ok = status == mpi_success .and. present_model
                    if (ok) ok = model == mpi_win_unified
                    if (ok) then
                        call mpi_win_shared_query(rows%window,0,mapped,disp,base,status)
                        ok = status == mpi_success
                        if (ok) ok = mapped >= bytes .and. c_associated(base)
                    end if
                else
                    rows%window = mpi_win_null
                end if
                call mpi_allreduce(ok,ready,1,mpi_logical,mpi_land,domain,status)
                if (status /= mpi_success) call fail_input_io_mpi(status,-1,"Agree isotope window mapping")
                if (ready) then
                    reason = "active"
                    call c_f_pointer(base,storage,[sizes(2)])
                    call rows%table%bind(storage,sizes(1))
                    call mpi_win_fence(0,rows%window)
                    if (mpi_rank == 0) call builder%publish(rows%table)
                    call mpi_win_fence(mpi_mode_nosucceed,rows%window)
                else
                    ! Free is collective. A failed query still leaves a valid
                    ! window on every rank, a failed allocation may not.
                    call mpi_allreduce(merge(1,0,rows%window/=mpi_win_null),windows,1,mpi_integer,mpi_sum,domain,status)
                    if (status /= mpi_success .or. (windows /= 0 .and. windows /= ranks)) &
                        call fail_input_io_mpi(status,-1,"Inconsistent isotope window allocation")
                    if (windows == ranks) call mpi_win_free(rows%window)
                end if
            end if
            if (.not. ready .and. allocated(rows%heap)) deallocate(rows%heap)
        end if
        call close_memory_domain(domain)
        if (rows%report == 2 .and. mpi_rank == 0) then
            write(error_unit,'(*(g0))') "isotope layout budget=",trim(accounting)," method=",method, &
                " reason=",trim(reason)," ranks=",ranks, &
                " active=",allocated(rows%heap)," one=",need_one," sms=",need_sms, &
                " legacy_share_B=",budget," root_limit_B=",construction_limit," build_peak_B=",cost%construction, &
                " publish_private_B=",cost%publish_private," shared_B=",cost%shared," heap_per_rank_B=",cost%heap, &
                " node_peak_B=",trim(observation(cost%peak))," publish_deficit_B=",publication_deficit
        end if
        if (rows%report > 0 .and. mpi_rank == 0) then
            call system_clock(finished)
            write(error_unit,'(*(g0))') 'isotope index active=',allocated(rows%heap),' groups=',builder%groups, &
                ' edges=',builder%edges,' degree=',builder%max_degree,' budget_B=',construction_limit, &
                ' peak_B=',trim(observation(merge(cost%peak,peak,shared_budget))), &
                ' largest=',builder%largest,' noncontiguous=',builder%split_groups, &
                ' method=',method,' deletions=',builder%deletions,' comparisons=',builder%comparisons, &
                ' build_s=',real(finished-started,real64)/rate
        end if
    end subroutine

    subroutine begin_column(rows,column,last_row,order,check_symmetry)
        class(direct_rows), intent(inout) :: rows
        integer, intent(in) :: column,last_row,order
        logical, intent(in) :: check_symmetry
        integer :: group, first, last, link, neighbor, lo, hi, mid, i

        rows%column = column
        rows%order = order
        if (.not. allocated(rows%heap)) then
            rows%last_row = last_row
            rows%cursor = column-1
            rows%check_symmetry = check_symmetry
            if (check_symmetry) then
                rows%j_code = csf_total_j_code(column)
                rows%parity = csf_parity_code(column)
            end if
            return
        end if

        rows%used = 0
        group = rows%table%group_of(column)
        first = rows%table%offsets(group)
        last = rows%table%offsets(group+1)-1
        ! Same-occupation off-diagonals contribute to SMS only. For one body
        ! emit the diagonal first, then merge the other groups.
        rows%diagonal = order == one_body
        if (rows%diagonal) then
            first = first+1
            last = rows%table%one_end(group)
        end if
        do link = first,last
            neighbor = rows%table%neighbors(link)
            lo = rows%table%starts(neighbor)
            hi = rows%table%starts(neighbor+1)
            do while (lo < hi)
                mid = lo+(hi-lo)/2
                if (rows%table%members(mid) < column) then
                    lo = mid+1
                else
                    hi = mid
                end if
            end do
            if (lo == rows%table%starts(neighbor+1)) cycle
            rows%used = rows%used+1
            rows%heap(rows%used) = heap_entry(lo,rows%table%starts(neighbor+1)-1)
        end do
        do i = rows%used/2,1,-1
            call rows%sift_down(i)
        end do
    end subroutine

    subroutine sift_down(rows,start)
        class(direct_rows), intent(inout) :: rows
        integer, intent(in) :: start
        integer :: parent,child
        type(heap_entry) :: item

        parent = start
        item = rows%heap(parent)
        do while (parent <= rows%used/2)
            child = 2*parent
            if (child < rows%used) then
                if (rows%table%members(rows%heap(child+1)%position) < &
                    rows%table%members(rows%heap(child)%position)) child = child+1
            end if
            if (rows%table%members(item%position) <= rows%table%members(rows%heap(child)%position)) exit
            rows%heap(parent) = rows%heap(child)
            parent = child
        end do
        rows%heap(parent) = item
    end subroutine

    logical function next(rows,row) result(found)
        class(direct_rows), intent(inout) :: rows
        integer, intent(out) :: row
        type(occupation_change) :: change

        found = .false.
        if (.not. allocated(rows%heap)) then
            do while (rows%cursor < rows%last_row)
                rows%cursor = rows%cursor+1
                row = rows%cursor
                if (rows%check_symmetry) then
                    if (csf_total_j_code(row) /= rows%j_code) cycle
                    if (csf_parity_code(row) /= rows%parity) cycle
                end if
                if (.not. screen_isotope_pair(rows%column,row,rows%order,change)) cycle
                found = .true.
                if (rows%report > 0) rows%visits(rows%order) = rows%visits(rows%order)+1
                return
            end do
            return
        end if
        if (rows%diagonal) then
            row = rows%column
            rows%diagonal = .false.
        else
            if (rows%used == 0) return
            row = rows%table%members(rows%heap(1)%position)
            if (rows%heap(1)%position == rows%heap(1)%last) then
                rows%heap(1) = rows%heap(rows%used)
                rows%used = rows%used-1
            else
                rows%heap(1)%position = rows%heap(1)%position+1
            end if
            if (rows%used > 1) call rows%sift_down(1)
        end if
        found = .true.
        if (rows%report > 0) rows%visits(rows%order) = rows%visits(rows%order)+1
    end function

    subroutine release(rows)
        class(direct_rows), intent(inout) :: rows
        integer(int64) :: totals(2), started, finished, rate
        if (.not. rows%traversing) return
        rows%traversing = .false.
        if (rows%report == 2) write(error_unit,'(*(g0))') "isotope traversal rank=",mpi_rank, &
            " indexed=",allocated(rows%heap)," one=",rows%visits(1)," sms=",rows%visits(2)
        if (.not. allocated(rows%heap)) return
        if (rows%report > 0) then
            call mpi_reduce(rows%visits,totals,2,mpi_integer8,mpi_sum,0,mpi_comm_world)
            call system_clock(started,rate)
        end if
        rows%table = group_table()
        call mpi_win_free(rows%window)
        deallocate(rows%heap)
        if (rows%report > 0 .and. mpi_rank == 0) then
            call system_clock(finished)
            write(error_unit,'(*(g0))') 'isotope rows one=',totals(1),' sms=',totals(2), &
                ' release_s=',real(finished-started,real64)/rate
        end if
        rows%visits = 0
    end subroutine
end module isotope_direct_rows
