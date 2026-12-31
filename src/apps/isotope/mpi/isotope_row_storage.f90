! One traversal order and one MPI window lifetime for both applications.
module isotope_row_storage
    use iso_fortran_env, only: int64
    use iso_c_binding, only: c_ptr, c_f_pointer, c_associated
    use mpi_f08
    use mpi_io_errors, only: fail_input_io_mpi
    use mpi_state, only: mpi_rank
    use mpi_memory_budget, only: memory_request
    use memory_budget, only: checked_product, checked_add
    use csf_quantum_queries, only: csf_total_j_code, csf_parity_code
    use isotope_pair_filter, only: screen_isotope_pair, occupation_change, one_body
    use isotope_group_index, only: group_builder, group_table, heap_entry, integer_bytes
    implicit none (type, external)
    private
    public :: publication_request, plan_index, private_peak

    type, public :: row_storage
        type(mpi_win) :: window = mpi_win_null
        type(group_table) :: table
        type(heap_entry), allocatable :: heap(:)
        integer :: used, column, last_row, order, cursor, j_code, parity
        logical :: diagonal, check_symmetry
    contains
        procedure :: install, indexed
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
        class(row_storage), intent(in) :: rows
        indexed = allocated(rows%heap)
    end function

    pure integer(int64) function private_peak(builder,ranks) result(peak)
        type(group_builder), intent(in) :: builder
        integer, intent(in) :: ranks
        integer(int64) :: heap_bytes
        heap_bytes = int(builder%max_degree,int64)*(storage_size(heap_entry(0,0))/8)
        peak = checked_add(builder%peak,checked_product(int(ranks,int64),heap_bytes))
    end function

    subroutine plan_index(builder,domain,ranks,need_one,need_sms,variant,budget,construction_limit,cap, &
        shared_budget,sizes)
        use memory_budget, only: unlimited
        use isotope_group_index, only: index_layout
        type(group_builder), intent(out) :: builder
        type(mpi_comm), intent(in) :: domain
        integer, intent(in) :: ranks, variant
        logical, intent(in) :: need_one, need_sms, shared_budget
        integer(int64), intent(in) :: budget, construction_limit, cap
        type(index_layout) :: cost
        integer(int64) :: peak
        integer, intent(out) :: sizes(3)
        integer :: status
        logical :: eligible

        sizes = 0
        peak = 0
        eligible = .false.
        if (mpi_rank == 0 .and. construction_limit > 0) then
            call builder%build(need_one,need_sms,construction_limit,use_deletions=variant == 2)
            cost = builder%layout(ranks)
            peak = private_peak(builder,ranks)
            if (builder%words > 0 .and. cost%peak > 0) then
                eligible = cap == unlimited .or. cost%peak <= cap
                if (.not. shared_budget) eligible = peak > 0 .and. peak <= budget
                if (eligible) sizes = [builder%groups,int(builder%words),builder%max_degree]
            end if
        end if
        call mpi_bcast(sizes,3,mpi_integer,0,domain,status)
        if (status /= mpi_success) call fail_input_io_mpi(status,-1,"Broadcast isotope index layout")
    end subroutine plan_index

    subroutine install(rows,builder,sizes,domain,ranks)
        class(row_storage), intent(inout) :: rows
        type(group_builder), intent(inout) :: builder
        integer, intent(in) :: sizes(3),ranks
        type(mpi_comm), intent(in) :: domain
        integer :: windows,status,disp
        integer(mpi_address_kind) :: bytes, mapped, model
        integer, pointer, contiguous :: storage(:)
        type(c_ptr) :: base
        logical :: ok, ready, present_model

        allocate(rows%heap(sizes(3)),stat=status)
        ok = status == 0
        call mpi_allreduce(ok,ready,1,mpi_logical,mpi_land,domain,status)
        if (status /= mpi_success) call fail_input_io_mpi(status,-1,"Agree isotope heap allocation")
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
            if (status /= mpi_success) call fail_input_io_mpi(status,-1,"Agree isotope window mapping")
            if (ready) then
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
    end subroutine install

    subroutine begin_column(rows,column,last_row,order,check_symmetry)
        class(row_storage), intent(inout) :: rows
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
        class(row_storage), intent(inout) :: rows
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
        class(row_storage), intent(inout) :: rows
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
    end function

    subroutine release(rows)
        class(row_storage), intent(inout) :: rows
        if (.not. allocated(rows%heap)) return
        rows%table = group_table()
        call mpi_win_free(rows%window)
        deallocate(rows%heap)
    end subroutine
end module isotope_row_storage
