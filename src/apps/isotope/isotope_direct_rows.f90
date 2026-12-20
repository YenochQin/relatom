! Single-node shared adjacency and rank-private ordered traversal.
module isotope_direct_rows
    use iso_fortran_env, only: int64, real64, error_unit
    use iso_c_binding, only: c_ptr, c_f_pointer, c_associated
    use mpi_f08
    use mpi_io_errors, only: fail_input_io_mpi
    use mpi_state, only: mpi_rank, mpi_process_count
    use mpi_memory_budget, only: coordinate_memory, open_memory_domain, close_memory_domain, memory_request, memory_grant
    use memory_snapshot, only: snapshot, group_identity, sample_memory
    use memory_settings, only: memory_policy, read_memory_policy
    use memory_budget, only: unlimited, checked_product, checked_add
    use selected_level_indices, only: active_level_count
    use csf_quantum_queries, only: csf_total_j_code, csf_parity_code
    use isotope_pair_filter, only: screen_isotope_pair, occupation_change, one_body
    use isotope_group_index, only: group_builder, group_table, heap_entry, integer_bytes
    implicit none (type, external)
    private
    public :: direct_rows

    type :: direct_rows
        private
        type(mpi_win) :: window = mpi_win_null
        type(group_table) :: table
        type(heap_entry), allocatable :: heap(:)
        integer :: used, column, last_row, order, cursor, j_code, parity
        logical :: diagonal, check_symmetry
        integer :: report = 0
        integer(int64) :: visits(2) = 0
    contains
        procedure :: initialize
        procedure :: begin_column
        procedure :: next
        procedure :: release
        procedure, private :: sift_down
    end type
contains
    subroutine initialize(rows,need_one,need_sms)
        class(direct_rows), intent(inout) :: rows
        logical, intent(in) :: need_one,need_sms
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

        call system_clock(started,rate)
        policy = read_memory_policy('RELATOM_ISOTOPE_INDEX_MIB',allow_zero=.true.)
        call get_environment_variable('RELATOM_ISOTOPE_INDEX',method,status=status)
        if (status == 1) method = 'd1'
        if (status < 0 .or. (method /= 'd1' .and. method /= 'd2')) &
            call fail_input_io_mpi(0,-1,'RELATOM_ISOTOPE_INDEX must be d1 or d2')
        variant = merge(2,1,method == 'd2')
        call open_memory_domain(domain,rows%report,policy%mode,policy%cap,variant)
        if (domain == mpi_comm_null) return
        call mpi_comm_size(domain,ranks,status)
        if (ranks /= mpi_process_count .or. policy%cap == 0) then
            call close_memory_domain(domain)
            return
        end if
        call sample_memory(data,detail=rows%report == 2,identity=identity)
        ! Initial angular buffer and per-level SMS products remain to be allocated.
        request%mandatory = 10_int64*(6*integer_bytes+storage_size(0.0_real64)/8)
        if (need_sms) request%mandatory = request%mandatory + int(active_level_count,int64)*storage_size(0.0_real64)/8
        request%demand = huge(0_int64)
        call coordinate_memory(domain,data,identity,request,grant,'isotope-index',0)
        local_limit = merge(grant%elastic,0_int64,grant%job_ready)
        ! Conservatively fit the full mapping in every rank's share. The leader
        ! also covers construction, including simultaneous old and new buffers.
        call mpi_allreduce(local_limit,budget,1,mpi_integer8,mpi_min,domain,status)
        if (policy%cap /= unlimited) budget = min(budget,policy%cap)
        sizes = 0
        peak = 0
        if (mpi_rank == 0 .and. budget > 0) then
            call builder%build(need_one,need_sms,budget,use_deletions=variant == 2)
            heap_bytes = int(builder%max_degree,int64)*(storage_size(heap_entry(0,0))/8)
            peak = checked_add(builder%peak,checked_product(int(ranks,int64),heap_bytes))
            if (builder%words > 0 .and. peak > 0 .and. peak <= budget) then
                sizes = [builder%groups,int(builder%words),builder%max_degree]
            end if
        end if
        call mpi_bcast(sizes,3,mpi_integer,0,domain,status)
        if (sizes(1) > 0) then
            allocate(rows%heap(sizes(3)),stat=status)
            ok = status == 0
            call mpi_allreduce(ok,ready,1,mpi_logical,mpi_land,domain,status)
            if (ready) then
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
                if (ready) then
                    call c_f_pointer(base,storage,[sizes(2)])
                    call rows%table%bind(storage,sizes(1))
                    call mpi_win_fence(0,rows%window)
                    if (mpi_rank == 0) call builder%publish(rows%table)
                    call mpi_win_fence(mpi_mode_nosucceed,rows%window)
                else if (rows%window /= mpi_win_null) then
                    call mpi_win_free(rows%window)
                end if
            end if
            if (.not. ready .and. allocated(rows%heap)) deallocate(rows%heap)
        end if
        call close_memory_domain(domain)
        if (rows%report > 0 .and. mpi_rank == 0) then
            call system_clock(finished)
            write(error_unit,'(*(g0))') 'isotope index active=',allocated(rows%heap),' groups=',builder%groups, &
                ' edges=',builder%edges,' degree=',builder%max_degree,' budget_B=',budget, &
                ' peak_B=',peak,' largest=',builder%largest,' noncontiguous=',builder%split_groups, &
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
