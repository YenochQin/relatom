! CI chooses storage before solver preflight. Keep the original serial
! word limit distinct from MPI's maximum local entry count.
module ci_storage_plan
    use iso_fortran_env, only: int64,error_unit
    use solver_dimensions, only: davidson_options
    use solver_memory, only: solver_requirements,eigensolver_plan,local_packed_count, &
        ci_direct,ci_disk,ci_sparse,ci_dense
    use memory_budget, only: checked_add,checked_product,invalid,unknown
    use memory_settings, only: memory_report_mode
    use memory_snapshot, only: observation
    use ci_restart_units, only: restart_matrix_unit
    implicit none (type,external)
    private
    public :: choose_ci_storage,report_ci_storage,ci_restart_bytes,report_ci_restart
    integer, protected, public :: product_block=0
    character(8), parameter :: names(0:3) = [character(8) :: "direct","disk","sparse","dense"]

    type, public :: ci_choice
        integer :: storage=-1,limit=0
        integer(int64) :: tested=invalid,dense_threshold=unknown,maximum=invalid
        logical :: parallel=.false.
        character(24) :: reason="invalid"
    end type

    ! One timer per call site. Outer driver and inner solver intervals
    ! have different scopes and must never be added together.
    type, public :: ci_timer
        integer :: block=0,rank=0
        integer(int64) :: started=0,rate=0
    contains
        procedure :: start
        procedure :: mark
    end type
contains
    pure function choose_ci_storage(n,direct_limit,maximum,limit,parallel,ranks) result(choice)
        integer, intent(in) :: n,direct_limit,limit,ranks
        integer(int64), intent(in) :: maximum
        logical, intent(in) :: parallel
        type(ci_choice) :: choice

        choice%limit = limit
        choice%parallel = parallel
        choice%maximum = maximum
        if (n < 1 .or. ranks < 1 .or. maximum < 0) return
        if (n <= direct_limit) then
            choice%storage = ci_direct
            choice%reason = "direct_order"
            choice%tested = n
            choice%limit = direct_limit
            return
        end if
        if (parallel) then
            choice%tested = maximum
            choice%dense_threshold = ((int(n,int64)+ranks-1)/ranks)*((int(n,int64)+1)/2)
        else
            choice%tested = checked_add(maximum,maximum/2+mod(maximum,2_int64)+n+1_int64)
            if (choice%tested < 0) return
        end if
        if (choice%tested > limit) then
            choice%storage = ci_disk
            choice%reason = "over_limit"
        else if (.not. parallel) then
            choice%storage = ci_sparse
            choice%reason = "within_word_limit"
        else if (maximum < choice%dense_threshold) then
            choice%storage = ci_sparse
            choice%reason = "below_dense_threshold"
        else
            choice%storage = ci_dense
            choice%reason = "packed_triangle"
        end if
    end function

    ! Four int32 header fields, one int32 count and binary64 shift per
    ! local row, then one int32 partner and one binary64 value per entry.
    pure integer(int64) function ci_restart_bytes(rows,entries) result(bytes)
        integer(int64), intent(in) :: rows,entries
        bytes = checked_add(16_int64,checked_product(12_int64,checked_add(rows,entries)))
    end function

    subroutine report_ci_restart(block,rank,header_found,rows,restored,entries,saved)
        integer, intent(in) :: block,rank,rows,restored
        logical, intent(in) :: header_found
        integer(int64), intent(in) :: entries,saved
        integer(int64) :: total,read_bytes
        character(8) :: mode

        if (memory_report_mode() /= 2) return
        total = ci_restart_bytes(int(rows,int64),entries)
        read_bytes = 0
        mode = "cold"
        if (header_found) then
            mode = merge("complete","partial ",restored == rows)
            read_bytes = ci_restart_bytes(int(restored,int64),saved)
        end if
        write(error_unit,'(*(g0))') "CI restart block=",block," rank=",rank," mode=",trim(mode), &
            " local_rows=",rows," restored_rows=",restored," read_B=",read_bytes," write_B=",total-read_bytes
    end subroutine

    subroutine report_ci_storage(choice,block,n,rank,ranks,entries,roots,levels,options,checks)
        type(ci_choice), intent(in) :: choice
        integer, intent(in) :: block,n,rank,ranks,roots,levels
        integer(int64), intent(in) :: entries
        type(davidson_options), intent(in) :: options
        logical, intent(in) :: checks
        type(solver_requirements) :: plan
        integer(int64) :: rows,length,local,packed
        integer :: mode,status
        logical :: opened
        character(8) :: unit

        if (memory_report_mode() /= 2) return
        product_block = block
        unit = merge("entries","words  ",choice%parallel)
        if (choice%storage == ci_direct) unit = "csfs"
        rows = 0
        if (n > rank) rows = 1+(n-rank-1)/ranks
        length = ci_restart_bytes(rows,entries)
        inquire(unit=restart_matrix_unit,opened=opened,iostat=status)
        if (status /= 0) opened = .false.
        write(error_unit,'(*(g0))') "CI storage block=",block," order=",n," mode=",trim(names(choice%storage)), &
            " max_rank_entries=",choice%maximum," limit=",choice%limit," unit=",trim(unit), &
            " reason=",trim(choice%reason)," rank=",rank," ranks=",ranks," local_entries=",entries, &
            " tested=",choice%tested," dense_threshold=",trim(observation(choice%dense_threshold)), &
            " rows=",rows," restart_B=",trim(observation(length))," stream_open=",opened
        ! All paths reuse the assembled stream. No extra descriptor or file
        ! is needed for disk multiplication. Model eligible layouts locally;
        ! do not turn their independent peaks into competing grants.
        do mode = ci_direct,ci_dense
            if ((mode == ci_direct) .neqv. (choice%storage == ci_direct)) cycle
            if (mode == ci_dense .and. .not. choice%parallel) cycle
            local = entries
            packed = 0
            if (mode == ci_direct .and. (n>1 .or. choice%parallel)) packed = local_packed_count(n,0,1)
            if (mode == ci_dense) then
                packed = local_packed_count(n,rank,ranks)
                local = packed
            end if
            plan = eigensolver_plan(n,roots,levels,mode,local,options,choice%parallel,rank==0,checks,.false.,.true.)
            write(error_unit,'(*(g0))') "CI candidate block=",block," rank=",rank," mode=",trim(names(mode)), &
                " selected=",mode == choice%storage," roots=",roots," levels=",levels," packed_entries=",packed, &
                " matrix_B=",trim(observation(plan%matrix))," peak_B=",trim(observation(plan%peak())), &
                " extra_files=0 extra_disk_B=0 product_read_B=",trim(observation(merge(length,0_int64,mode == ci_disk)))
        end do
    end subroutine

    subroutine start(self,block,rank)
        class(ci_timer), intent(out) :: self
        integer, intent(in) :: block,rank
        if (memory_report_mode() /= 2) return
        self%block = block
        self%rank = rank
        call system_clock(self%started,self%rate)
    end subroutine

    subroutine mark(self,phase)
        class(ci_timer), intent(inout) :: self
        character(*), intent(in) :: phase
        integer(int64) :: now,maximum,elapsed
        if (self%rate <= 0) return
        call system_clock(now,count_max=maximum)
        elapsed = now-self%started
        if (now < self%started) elapsed = maximum-self%started+1+now
        write(error_unit,'(*(g0))') "CI interval block=",self%block," rank=",self%rank," phase=",trim(phase), &
            " ticks=",elapsed," ticks_per_s=",self%rate
        call system_clock(self%started)
    end subroutine
end module ci_storage_plan
