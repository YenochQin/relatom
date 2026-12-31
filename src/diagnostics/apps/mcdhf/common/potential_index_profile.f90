! One independent CSV per rank. Fine-grained clocks are opt-in and never wrap a floating-point sum.
module potential_index_profile
    use iso_fortran_env, only: int64, real64
    use input_error_handling, only: fail_file_io
    use angular_solver_input, only: angular_input
    use potential_group_index, only: potential_index, index_mode
    implicit none (type, external)
    private
    public :: potential_sample, open_potential_profile, close_potential_profile, potential_tick, record_index_build
    character(8) :: mode="off"
    integer :: profile_unit=-1
    integer(int64) :: rate=0, build_ticks=0

    type :: potential_sample
        logical :: active=.false., timed=.false.
        integer(int64) :: examined=0, selected=0, searches(3)=0, hits(3)=0, equivalent(3)=0
        integer(int64) :: appended(3)=0, normalization_ticks=0
        integer(int64) :: started=0, elapsed=0, select_ticks=0, setup_ticks=0, search_ticks(3)=0
        integer(int64) :: io_start(4)=0
    contains
        procedure :: begin => begin_sample
        procedure :: report => report_sample
    end type
contains
    subroutine open_potential_profile(prefix,creation)
        character(*), intent(in) :: prefix,creation
        integer :: status
        character(:), allocatable :: path
        call get_environment_variable("RELATOM_POTENTIAL_PROFILE",mode,status=status)
        if (status==1) mode="off"
        if ((status/=0 .and. status/=1) .or. .not.any(mode==["off   ","counts","first ","timing"])) &
            call fail_file_io("RELATOM_POTENTIAL_PROFILE",status,"Expected off, counts, first or timing")
        if (mode=="off") return
        call system_clock(count_rate=rate)
        if (rate<=0) call fail_file_io("Potential profile",0,"Monotonic clock unavailable")
        path=trim(prefix)//".potential.csv"
        open(newunit=profile_unit,file=path,action="write",status=creation,iostat=status)
        if (status/=0) call fail_file_io("Open potential profile",status,path)
        write(profile_unit,"(a)") "epoch,rank,orbital,requested,lookup_B,bitmap_B,groups,examined,selected,"// &
            "da_queries,ya_queries,xa_queries,da_hits,ya_hits,xa_hits,linear_comparisons,"// &
            "da_linear_equivalent,ya_linear_equivalent,xa_linear_equivalent,timed,index_build_s,group_s,"// &
            "lookup_setup_s,selection_s,da_search_s,ya_search_s,xa_search_s,sparse_B,directory_B,payload_B,reads,"// &
            "da_appends,ya_appends,xa_appends,normalization_s"
    end subroutine

    subroutine close_potential_profile()
        integer :: status
        if (profile_unit/=-1) then
            close(profile_unit,iostat=status)
            if (status/=0) call fail_file_io("Close potential profile",status,"Cannot close CSV")
        end if
        profile_unit=-1
        mode="off"
        build_ticks=0
    end subroutine

    integer(int64) function potential_tick() result(ticks)
        call system_clock(count=ticks)
    end function

    subroutine record_index_build(ticks)
        integer(int64), intent(in) :: ticks
        build_ticks=ticks
    end subroutine

    function group_io() result(counters)
        integer(int64) :: counters(4)
        counters=[angular_input%sparse_bytes,angular_input%directory_bytes,angular_input%payload_bytes,angular_input%reads]
    end function

    subroutine begin_sample(self,epoch,using_table)
        class(potential_sample), intent(out) :: self
        integer(int64), intent(in) :: epoch
        logical, intent(in) :: using_table
        self%active=profile_unit/=-1 .and. using_table
        self%timed=self%active .and. (mode=="timing" .or. (mode=="first" .and. epoch==1))
        if (self%active) then
            self%io_start=group_io()
            self%started=potential_tick()
        end if
    end subroutine

    subroutine report_sample(self,epoch,rank,orbital,index)
        class(potential_sample), intent(in) :: self
        integer(int64), intent(in) :: epoch
        integer, intent(in) :: rank,orbital
        type(potential_index), intent(in) :: index
        integer(int64) :: linear
        integer :: status
        real(real64) :: seconds
        if (.not.self%active) return
        seconds=1.0_real64/real(rate,real64)
        linear=merge(0_int64,sum(self%equivalent),allocated(index%slots))
        write(profile_unit,'(*(g0,:,","))',iostat=status) epoch,rank,orbital,trim(index_mode), &
            index%lookup_bytes,index%bitmap_bytes,index%entries,self%examined,self%selected,self%searches,self%hits, &
            linear,self%equivalent,merge(1,0,self%timed),seconds*build_ticks,seconds*self%elapsed,seconds*self%setup_ticks, &
            seconds*self%select_ticks,seconds*self%search_ticks,group_io()-self%io_start, &
            self%appended,seconds*self%normalization_ticks
        if (status/=0) call fail_file_io("Write potential profile",status,"Cannot record request")
        build_ticks=0
    end subroutine
end module potential_index_profile
