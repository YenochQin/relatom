module transfer_groups
    use iso_fortran_env, only: int32, int64, real64, error_unit
    use binary_stream_writer, only: stream_writer, require_stream
    use biorthogonal_angular_cache, only: fail_cache_output
    use biorthogonal_staging, only: collect_transfers, staging_bytes, segment_capacity, drain_staging
    use biorthogonal_budget, only: transfer_budget,transfer_cost,group_cost
    use memory_settings, only: observed_room, auto_policy
    use memory_budget, only: unlimited
    use grasp_parameters, only: orbital_index_radix
    implicit none (type, external)
    private
    public :: group_buffer, sort_allowance, prepare_group, collect_group, plan_scatter
    public :: scatter, write_group
    integer(int64), parameter :: integer_bytes = storage_size(0)/8
    ! Three input indices, one real weight and one permutation index per contribution.
    integer(int64), parameter :: record_bytes = 3*integer_bytes + 16
    integer(int64), parameter :: label_limit = int(orbital_index_radix,int64)*orbital_index_radix

    type :: group_buffer
        integer(int32), allocatable :: bra(:), ket(:), labels(:)
        integer(int64), allocatable :: source(:), ends(:)
        real(real64), allocatable :: weights(:)
        integer :: first_label, last_label
        integer(int64) :: staged, batch, pair_count
        type(transfer_cost) :: cost
    end type
contains
    integer(int64) function sort_allowance(plan,counts) result(budget)
        type(transfer_budget), intent(in) :: plan
        integer(int64), intent(in) :: counts(:)
        integer(int64) :: available
        budget = plan%limit
        if (.not. plan%coordinated .and. plan%policy%mode == auto_policy .and. any(counts > 0)) then
            available = observed_room()
            if (available >= 0 .and. (budget == unlimited .or. available < budget)) budget = available
        end if
    end function

    subroutine prepare_group(data,group,n,block_index,budget,plan)
        type(group_buffer), intent(out) :: data
        integer, intent(in) :: group,block_index
        integer(int64), intent(in) :: n,budget
        type(transfer_budget), intent(in) :: plan
        integer(int64) :: bytes,peak
        if (n < 1 .or. n > (huge(n)-staging_bytes-8*label_limit)/record_bytes) &
            call fail_cache_output("Invalid biorthogonal transfer count")
        bytes = record_bytes*n
        ! A whole group and at least one counter are unavoidable. Under
        ! the coordinated grant only the 20-byte input coexists with this
        ! group's buffer. Collection releases it before the permutation.
        if (plan%coordinated) then
            call check_budget(bytes+8,budget,block_index,group)
            if (staging_bytes+(record_bytes-8)*n > budget) call drain_staging()
        else if (budget >= 0 .and. staging_bytes+bytes > budget) then
            call drain_staging()
        end if
        data%staged = staging_bytes
        peak = data%staged + (record_bytes-8)*n
        call check_budget(max(bytes,peak),budget,block_index,group)
    end subroutine

    subroutine collect_group(data,n,group)
        type(group_buffer), intent(inout) :: data
        integer(int64), intent(in) :: n
        integer, intent(in) :: group
        integer :: status
        allocate(data%bra(n),data%ket(n),data%labels(n),data%weights(n),stat=status)
        if (status /= 0) call fail_cache_output("Cannot allocate biorthogonal transfer records")
        call collect_transfers(group,data%bra,data%ket,data%labels,data%weights)
    end subroutine

    subroutine plan_scatter(data,group,n,block_index,budget,plan)
        type(group_buffer), intent(inout) :: data
        integer, intent(in) :: group,block_index
        integer(int64), intent(in) :: n,budget
        type(transfer_budget), intent(in) :: plan
        integer(int64) :: span
        ! Bound the histogram by the occupied label range rather than the full radix squared.
        data%first_label = minval(data%labels)
        data%last_label = maxval(data%labels)
        if (data%first_label <= 0 .or. data%last_label >= label_limit) call fail_cache_output("Invalid biorthogonal transfer label")
        span = int(data%last_label,int64)-data%first_label+1
        data%batch = min(int(segment_capacity(),int64),n)
        data%cost = group_cost(n,span,data%batch,data%staged,staging_bytes)
        if (data%cost%peak < 0) call fail_cache_output("Biorthogonal group size overflow")
        if (plan%coordinated) call check_budget(data%cost%scatter-staging_bytes,budget,block_index,group)
        if (budget >= 0 .and. data%cost%scatter > budget) then
            call drain_staging()
            data%cost = group_cost(n,span,data%batch,data%staged,staging_bytes)
        end if
        call check_budget(data%cost%peak,budget,block_index,group)
    end subroutine

    subroutine scatter(data,n)
        type(group_buffer), intent(inout) :: data
        integer(int64), intent(in) :: n
        integer :: label,status
        integer(int64) :: i,frequency,previous
        allocate(data%ends(data%first_label:data%last_label),data%source(n),stat=status)
        if (status /= 0) call fail_cache_output("Cannot allocate biorthogonal counting sort workspace")
        data%ends = 0
        do i = 1,n
            label = data%labels(i)
            data%ends(label) = data%ends(label) + 1
        end do

        ! Exclusive prefixes become inclusive ends as indices are scattered in emission order.
        previous = 0
        data%pair_count = 0
        do label = data%first_label,data%last_label
            if (data%ends(label) > 0) data%pair_count = data%pair_count + 1
            frequency = data%ends(label)
            data%ends(label) = previous
            previous = previous + frequency
        end do
        do i = 1,n
            label = data%labels(i)
            data%ends(label) = data%ends(label) + 1
            data%source(data%ends(label)) = i
        end do
    end subroutine

    subroutine write_group(data,n,output)
        type(group_buffer), intent(inout) :: data
        type(stream_writer), intent(inout) :: output
        integer(int64), intent(in) :: n
        real(real64), allocatable :: weight_batch(:)
        integer(int64) :: previous,i,j,last
        integer :: label,status
        ! Reuse the label array for the directory once the stable permutation is complete.
        call output%append([data%pair_count,n])
        previous = 0
        i = 0
        do label = data%first_label,data%last_label
            if (data%ends(label) == previous) cycle
            i = i+1
            data%labels(i) = label
            previous = data%ends(label)
        end do
        call output%append(data%labels(:data%pair_count))
        call output%pad_align8()
        call output%append(0_int64)
        ! The kth occupied label is at least data%first_label+k-1, so compact in place.
        do i=1,data%pair_count
            data%ends(data%first_label+i-1) = data%ends(data%labels(i))
        end do
        call output%append(data%ends(data%first_label:data%first_label+data%pair_count-1))
        deallocate(data%ends)
        do j = 1,n
            data%labels(j) = data%bra(data%source(j))
        end do
        call output%append(data%labels)
        do j = 1,n
            data%labels(j) = data%ket(data%source(j))
        end do
        call output%append(data%labels)
        deallocate(data%bra,data%ket,data%labels)
        allocate(weight_batch(data%batch),stat=status)
        if (status /= 0) call fail_cache_output("Cannot allocate biorthogonal weight batch",status)
        i = 1
        do while (i <= n)
            last = i-1 + min(data%batch,n-i+1)
            do j = i,last
                weight_batch(j-i+1) = data%weights(data%source(j))
            end do
            call output%append(weight_batch(:last-i+1))
            call require_stream(output)
            i = last+1
        end do
    end subroutine

    subroutine check_budget(bytes, budget, block_index, group)
        integer(int64), intent(in) :: bytes, budget
        integer, intent(in) :: block_index, group
        if (budget == unlimited .or. bytes <= budget) return
        write(error_unit,'(*(g0))') "Biorthogonal sort block=",block_index," group=",group, &
            " required_B=",bytes," budget_B=",budget
        call fail_cache_output("Insufficient biorthogonal counting sort budget")
    end subroutine
end module transfer_groups
