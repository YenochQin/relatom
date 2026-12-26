! Deterministic page ownership, private stream and stable-order checks.
program angular_pool_probe
    use iso_fortran_env, only: int64,real64
    use iso_c_binding, only: c_size_t
    use angular_page_pool, only: page_pool
    use angular_runs, only: sorted_runs,merge_bytes
    use angular_sort_budget, only: sort_policy,sort_limits,auto_policy,fixed_policy,report_policy
    use coefficient_staging, only: coefficient_channel,initialize_channels,load_sort_input
    use memory_budget, only: mib
    implicit none (type,external)
#ifdef CACHE_WRAP_MALLOC
    interface
        subroutine fail_allocation(first,bytes) bind(c)
            import c_size_t
            integer(c_size_t), value :: first,bytes
        end subroutine
    end interface
#endif
    character(32) :: mode
    integer :: cap
    call get_command_argument(1,mode)
    if (mode /= "") then
        call variable_stream(.false.)
        error stop "corruption accepted"
    end if
    call variable_stream(.false.)
    call variable_stream(.true.)
    call competing_channels(.false.)
    call competing_channels(.true.)
    call first_page()
    do cap = 64,256,64
        if (cap /= 192) call sizing(cap)
    end do
    print *, "pool verified"
contains
    subroutine first_page()
        type(coefficient_channel) :: ch(31:32)
        type(page_pool) :: pool
        integer, allocatable :: c(:),p(:),l(:)
        real(real64), allocatable :: v(:)
        integer :: i,n
        call initialize_channels(ch,"first",0,1,32)
        call pool%start(ch,sort_policy(mode=auto_policy),sort_limits(applied=mib,source="host"),32)
#ifdef CACHE_WRAP_MALLOC
        call fail_allocation(0_c_size_t,384_c_size_t)
#endif
        do i = 1,16
            call pool%append(ch,31,1,1,217,real(i,real64))
        end do
#ifdef CACHE_WRAP_MALLOC
        if (pool%allocation_failures /= 1 .or. pool%page_size /= 16) error stop "first page retry"
        call fail_allocation(0_c_size_t,192_c_size_t)
        call pool%append(ch,32,2,2,217,-1.0_real64)
#endif
        call pool%seal(ch)
        if (ch(31)%batches > 0) then
            if (ch(31)%batches /= 1) error stop "single interval"
            call ch(31)%merge_runs(1,31,20_int64*16)
            call ch(31)%runs%take_output(c,p,l,v)
            call ch(31)%runs%next(c,p,l,v,n)
            if (n /= 16 .or. allocated(ch(31)%runs%frames)) error stop "single readback"
        else
            call load_sort_input(31,1,16,c,p,l,v,ch(31))
        end if
        do i = 1,16
            if (transfer(v(i),0_int64) /= transfer(real(i,real64),0_int64)) error stop "first page values"
        end do
    end subroutine

    subroutine sizing(batch_mib)
        integer, intent(in) :: batch_mib
        type(coefficient_channel) :: channels(31:32)
        type(page_pool) :: pool
        type(sort_limits) :: limits
        integer :: policy
        limits = sort_limits(applied=2048*mib,source="host")
        do policy = report_policy,fixed_policy
            call initialize_channels(channels,"size",0,1,8)
            call pool%start(channels,sort_policy(mode=policy),limits)
            if (pool%page_size /= 0) error stop "legacy control"
            call pool%seal(channels)
        end do
        call initialize_channels(channels,"size",0,1,8)
        call pool%start(channels,sort_policy(mode=auto_policy),limits,4096,batch_mib)
        if (20_int64*pool%batch_limit > batch_mib*mib .or. &
            20_int64*(pool%batch_limit+4096) <= batch_mib*mib) error stop "page aligned batch"
        call pool%seal(channels)
        if (pool%live /= 0) error stop "empty rank"
        limits%source = "unknown_headroom"
        call initialize_channels(channels,"size",0,1,8)
        call pool%start(channels,sort_policy(mode=auto_policy),limits)
        if (pool%page_size /= 0) error stop "unverified grant"
        call pool%seal(channels)
    end subroutine

    subroutine competing_channels(tied)
        logical, intent(in) :: tied
        type(coefficient_channel) :: ch(31:33)
        type(page_pool) :: pool
        integer :: pages,i,j,c,done,used,counts(31:33),victim
        integer, allocatable :: cols(:),positions(:),labels(:)
        real(real64), allocatable :: values(:)
        call initialize_channels(ch,"mixed",0,1,8)
        call pool%start(ch,sort_policy(mode=auto_policy),sort_limits(applied=8192,source="host"),8)
        pages = int((pool%budget-pool%live-pool%reserve)/pool%page_bytes)
        if (pages < 5) error stop "test grant"
        counts = 0
        if (tied) then
            counts(31:32) = (pages/2)*8
            if (mod(pages,2) /= 0) counts(33) = 8
            victim = 31
        else
            counts(31) = 1
            counts(32) = (pages-1)*8
            victim = 32
        end if
        do c = 31,33
            do i = 1,counts(c)
                call pool%append(ch,c,c,i,217,real(i,real64))
            end do
        end do
        if (pool%drains /= 0) error stop "premature spill"
#ifdef CACHE_WRAP_MALLOC
        if (.not. tied) call fail_allocation(0_c_size_t,8*int(pool%batch_limit,c_size_t))
#endif
        counts(33) = counts(33)+1
        call pool%append(ch,33,33,counts(33),217,real(counts(33),real64))
        if (pool%first_victim /= victim .or. pool%recycled < 1) error stop "wrong victim"
#ifdef CACHE_WRAP_MALLOC
        if (.not. tied .and. pool%allocation_failures /= 1) error stop "packing retry"
#endif
        do j = 1,1200
            c = 31+mod(j,3)
            counts(c) = counts(c)+1
            call pool%append(ch,c,c,counts(c),217,real(counts(c),real64))
        end do
        call pool%seal(ch)
        if (pool%peak > pool%budget .or. pool%largest_batch > pool%batch_limit) error stop "over budget"
        do c = 31,33
            if (ch(c)%appended /= counts(c)) error stop "channel length"
            if (ch(c)%batches > 0) then
                call ch(c)%merge_runs(1,c,merge_bytes(2,3))
                call ch(c)%runs%take_output(cols,positions,labels,values)
            else
                call load_sort_input(c,1,counts(c),cols,positions,labels,values,ch(c))
            end if
            done = 0
            do while (done < counts(c))
                used = size(cols)
                if (ch(c)%batches > 0) call ch(c)%runs%next(cols,positions,labels,values,used)
                do i = 1,used
                    if (cols(i) /= c .or. positions(i) /= done+i .or. labels(i) /= 217 .or. &
                        transfer(values(i),0_int64) /= transfer(real(done+i,real64),0_int64)) error stop "lost prefix"
                end do
                done = done+used
            end do
            if (done /= counts(c)) error stop "long prefix"
        end do
    end subroutine

    subroutine variable_stream(materialize)
        logical, intent(in) :: materialize
        type(sorted_runs) :: runs
        integer, parameter :: widths(*) = [1,17,2,31,6,3,11]
        integer :: i,j,n,ordinal,total,key,offset,used
        integer :: col(31),pos(31),label(31)
        real(real64) :: val(31)
        integer, allocatable :: c(:),p(:),l(:)
        real(real64), allocatable :: v(:)
        logical :: ok
        integer(int64) :: before
        call runs%start("variable",1,42,1,variable=.true.)
        total = 0
        do i = 1,129
            n = widths(1+mod(i-1,size(widths)))
            before = runs%directory_bytes()
            if (i == 9) then
                call runs%reserve_frame(runs%directory_request()-1,ok)
                if (ok) error stop "directory overlap"
#ifdef CACHE_WRAP_MALLOC
                call fail_allocation(0_c_size_t,256_c_size_t)
                call runs%reserve_frame(256_int64,ok)
                if (ok) error stop "directory allocation"
#endif
                if (runs%directory_bytes() /= before .or. runs%frame_count /= 8) error stop "lost index"
            end if
            call runs%reserve_frame(runs%directory_request(),ok)
            if (.not. ok) error stop "reserve directory"
            do j = 1,n
                ordinal = total+j
                col(j) = ordinal
                pos(j) = 1+(ordinal-1)/4
                label(j) = 1+mod(ordinal,5)
                val(j) = coefficient(ordinal)
            end do
            call runs%append(col(:n),pos(:n),label(:n),val(:n))
            if (runs%frames(i)%byte_pos /= 1+20*total+72*(i-1) .or. runs%frames(i)%record_count /= n) &
                error stop "frame entry"
            total = total+n
        end do
        if (runs%stream_bytes() /= 20*total+72*129) error stop "variable disk charge"
        if (mode == "offset") runs%frames(2)%byte_pos = huge(0_int64)
        if (mode == "count") runs%frames(3)%record_count = 0
        if (mode == "header") write(runs%unit,pos=runs%frames(31)%byte_pos+32) -1_int64
        if (mode == "footer") write(runs%unit,pos=runs%stream_bytes()-7) -1_int64
        runs%window_capacity = 4
        call runs%finish(int(total,int64),merge_bytes(3,4),materialize)
        if (runs%passes /= merge(5,4,materialize)) error stop "variable pass count"
        call runs%take_output(c,p,l,v)
        used = 0
        offset = 0
        do key = 1,5
            do i = 1,total
                if (1+mod(i,5) /= key) cycle
                if (offset == used) then
                    call runs%next(c,p,l,v,used)
                    offset = 0
                end if
                offset = offset+1
                if (l(offset) /= key .or. c(offset) /= i .or. p(offset) /= 1+(i-1)/4 .or. &
                    transfer(v(offset),0_int64) /= transfer(coefficient(i),0_int64)) error stop "unstable run"
            end do
        end do
        if (runs%offset /= total .or. allocated(runs%frames)) error stop "directory lifetime"
    end subroutine

    real(real64) function coefficient(i)
        integer, intent(in) :: i
        coefficient = merge(-0.0_real64,real(i,real64),mod(i,3)==0)
    end function
end program angular_pool_probe
