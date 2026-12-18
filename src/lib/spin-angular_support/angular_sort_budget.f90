! Size the private T/V sort buffers once per block, after loading the CSFs.
! The directory, CSFs, physical segments and solver have separate lifetimes.
module angular_sort_budget
    use iso_fortran_env, only: int64, error_unit
    use input_error_handling, only: fail_file_io
    use angular_staging_config, only: batch_capacity
    use rangular_profile, only: record_stage,stage_clock
    implicit none (type, external)
    private
    public :: channel_capacity
    integer(int64), parameter :: mib = 1048576_int64
contains
    integer function channel_capacity(channels,local_ranks,rank,block_index) result(capacity)
        integer, intent(in) :: channels,local_ranks,rank,block_index
        integer(int64) :: started,available,budget,amount,bytes_per_slot
        integer :: status
        character(32) :: value
        character(24) :: source

        started = stage_clock()
        call get_environment_variable("RELATOM_ANGULAR_SORT_MIB",value,status=status)
        if (status == 1) value = "64"
        if ((status /= 0 .and. status /= 1) .or. len_trim(value) == 0 .or. verify(trim(value),"0123456789") /= 0) &
            call fail_file_io("RELATOM_ANGULAR_SORT_MIB",status,"Expected positive integer MiB per rank")
        read(value,*,iostat=status) amount
        if (status /= 0) call fail_file_io("RELATOM_ANGULAR_SORT_MIB",status,"Invalid MiB")
        if (amount < 1 .or. amount > shiftr(huge(amount),20)) &
            call fail_file_io("RELATOM_ANGULAR_SORT_MIB",0,"Sort budget outside supported range")

        ! Allow one buffer per channel, plus the final child frame, a parent
        ! conversion batch and the three frames of its two-way merge.
        bytes_per_slot = 20_int64*(channels+5)
        budget = amount*mib
        source = "rank_limit"
        available = linux_headroom()
        if (available < 0) then
            budget = min(budget,bytes_per_slot*batch_capacity)
            source = "unknown_headroom"
        else if (available/local_ranks/2 < budget) then
            budget = available/local_ranks/2
            source = "shared_headroom"
        end if
        capacity = int(min(int(huge(0),int64)/2_int64,budget/bytes_per_slot))
        if (capacity < 1) call fail_file_io("Angular sort",0,"Insufficient memory for minimum merge buffers",block_index)
        if (source /= "rank_limit") write(error_unit,'(a,i0,a,i0,2a,i0)') &
            "Angular sort rank=",rank," block=",block_index," "//trim(source)," channel_capacity=",capacity
        call record_stage("sort_channel_capacity",block_index,started,int(capacity,int64),storage=source)
    end function

    integer(int64) function linux_headroom() result(available)
        character(*), parameter :: root = "/sys/fs/cgroup"
        character(4096) :: line
        character(:), allocatable :: path
        integer :: unit,status,slash
        integer(int64) :: limit,current,kib
        logical :: exists

        available = -1
        open(newunit=unit,file="/proc/meminfo",status="old",action="read",iostat=status)
        if (status /= 0) return
        do
            read(unit,'(a)',iostat=status) line
            if (status /= 0) exit
            if (index(line,"MemAvailable:") /= 1) cycle
            read(line(14:),*,iostat=status) kib
            if (status == 0) available = kib*1024_int64
            exit
        end do
        close(unit)
        if (available < 0) return

        ! cgroup v2: compare each ancestor limit with usage at that same level.
        open(newunit=unit,file="/proc/self/cgroup",status="old",action="read",iostat=status)
        if (status /= 0) then
            available = -1
            return
        end if
        do
            read(unit,'(a)',iostat=status) line
            if (status /= 0) exit
            if (index(line,"0::/") == 1) exit
        end do
        close(unit)
        if (status /= 0 .or. index(line,"/../") > 0 .or. len_trim(line) == len(line)) then
            available = -1
            return
        end if
        path = root
        if (len_trim(line) > 4) path = root//trim(line(4:))
        do
            inquire(file=path//"/memory.max",exist=exists)
            if (.not. exists .and. path == root) exit
            call read_limit(path//"/memory.max",limit,status)
            if (status /= 0) exit
            if (limit >= 0) then
                call read_limit(path//"/memory.current",current,status)
                if (status /= 0) exit
                available = min(available,max(0_int64,limit-current))
            end if
            if (path == root) exit
            slash = scan(path,"/",back=.true.)
            path = path(:slash-1)
        end do
        if (status /= 0) available = -1
    end function

    subroutine read_limit(path,amount,status)
        character(*), intent(in) :: path
        integer(int64), intent(out) :: amount
        integer, intent(out) :: status
        integer :: unit
        character(48) :: value
        amount = -1
        open(newunit=unit,file=path,status="old",action="read",iostat=status)
        if (status /= 0) return
        read(unit,'(a)',iostat=status) value
        close(unit)
        if (status /= 0) return
        if (value /= "max") read(value,*,iostat=status) amount
    end subroutine
end module angular_sort_budget
