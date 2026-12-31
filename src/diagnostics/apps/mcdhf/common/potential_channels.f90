module potential_channels
    use iso_fortran_env, only: real64,int64
    use potential_cursor_base, only: group_cursor
    use angular_contractions, only: demand_capacity
    use angular_group_operations, only: scan_window_block
    use orbital_csf_basis, only: csf_count
    use hamiltonian_symmetry_blocks, only: csf_counts_by_block
    use angular_verification, only: verification_enabled,log_bits
    use angular_group_operations, only: wall_clock, channel_report
    use potential_index_profile, only: potential_sample,potential_tick
    use input_error_handling, only: fail_file_io
    implicit none (type,external)
    private
    type, public, extends(group_cursor) :: potential_cursor
        type(potential_sample) :: stats
        procedure(wall_clock), pointer, nopass :: clock
        procedure(channel_report), pointer, nopass :: report
        integer :: flips(2)=0,block,channel
        logical :: probe=.false., measure_absolute=.false.
        real(real64) :: sums(2,2)=0
    contains
        procedure :: begin_groups
        procedure :: selected_group
        procedure :: matching_index
        procedure :: start_channel
        procedure :: normalized_sum
    end type
contains
    subroutine begin_groups(self,block,channel)
        class(potential_cursor), intent(inout) :: self
        integer, intent(in) :: block,channel
        csf_count=csf_counts_by_block(block)
        self%block=block
        self%channel=channel
        if (self%direct) call scan_window_block(block,self%orbital,self%window,self%clock,self%report, &
            max(1,demand_capacity),eol=self%eol,required=self%requested,only_channel=channel, &
            flips=self%flips,absolute=self%measure_absolute)
        call self%open_range(block,channel)
    end subroutine

    logical function selected_group(self,one_electron) result(selected)
        class(potential_cursor), intent(inout) :: self
        logical, intent(in) :: one_electron
        integer(int64) :: started
        logical :: timed

        timed=self%stats%timed
        if (timed) started=potential_tick()
        selected=.false.
        do while (self%advance())
            if (self%stats%active) self%stats%examined=self%stats%examined+1
            if (.not.self%relevant(one_electron)) cycle
            selected=.true.
            if (self%stats%active) self%stats%selected=self%stats%selected+1
            exit
        end do
        if (timed) self%stats%select_ticks=self%stats%select_ticks+(potential_tick()-started)
    end function

    integer function matching_index(self,kind,label,labels,n) result(position)
        class(potential_cursor), intent(inout) :: self
        integer, intent(in) :: kind,label,n
        integer, allocatable, intent(in) :: labels(:)
        integer(int64) :: started
        logical :: timed

        timed=self%stats%timed
        if (timed) started=potential_tick()
        position=self%locate(kind,label,labels,n)
        if (timed) self%stats%search_ticks(kind)=self%stats%search_ticks(kind)+(potential_tick()-started)
        if (timed .and. self%indexed .and. position/=0) then
            if (position<1 .or. position>n) call fail_file_io("Potential index",0,"Invalid coefficient index")
            if (labels(position)/=label) call fail_file_io("Potential index",0,"Wrong coefficient label")
        end if
        if (self%stats%active) then
            self%stats%searches(kind)=self%stats%searches(kind)+1
            if (position>0) self%stats%hits(kind)=self%stats%hits(kind)+1
            self%stats%equivalent(kind)=self%stats%equivalent(kind)+merge(position,n,position>0)
        end if
    end function

    subroutine start_channel(self,multipole_rank,diagonal_y,diagonal_x)
        class(potential_cursor), intent(inout) :: self
        integer, intent(in) :: multipole_rank,diagonal_y,diagonal_x
        integer(int64) :: started
        logical :: timed

        timed=self%stats%timed
        if (timed) started=potential_tick()
        call self%start_index(multipole_rank,diagonal_y,diagonal_x)
        if (timed) self%stats%setup_ticks=self%stats%setup_ticks+(potential_tick()-started)
    end subroutine

    real(real64) function normalized_sum(self) result(value)
        class(potential_cursor), intent(inout) :: self
        integer(int64) :: started
        logical :: timed

        timed=self%stats%timed
        if (timed) started=potential_tick()
        value=self%coefficient()
        if (self%measure_absolute) then
            associate(k=>merge(1,2,self%channel==31))
                self%sums(:,k)=self%sums(:,k)+[value,self%window%absolute(self%position)]
            end associate
        end if
        if (verification_enabled.and..not.self%probe) &
            call log_bits("group",self%orbital,self%block,self%channel,int(self%label,int64),value)
        value=0.5_real64*value/self%weight
        if (verification_enabled.and..not.self%probe) &
            call log_bits("normalized",self%orbital,self%block,self%channel,int(self%label,int64),value)
        if (timed) self%stats%normalization_ticks=self%stats%normalization_ticks+(potential_tick()-started)
    end function
end module potential_channels
