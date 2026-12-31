module potential_cursor_base
    use iso_fortran_env, only: real64,int64
    use angular_contractions, only: replay_index, contraction_bounds, contracted_values, contracted_labels
    use angular_group_operations, only: window_result
    use angular_solver_input, only: angular_input
    use angular_reader, only: decode_mcp_label
    use grasp_parameters, only: orbital_index_radix
    use orbital_csf_basis, only: orbital_count
    use scf_iteration_state, only: y_potential_coefficient_labels, exchange_coefficient_labels
    implicit none (type,external)
    private
    type, public :: group_cursor
        integer :: orbital, column, label, first, partner, orbitals(4), matches
        integer(int64) :: position,last
        logical :: direct, indexed, eol
        logical, allocatable :: requested(:)
        type(window_result) :: window
        real(real64) :: weight
    contains
        procedure :: initialize
        procedure :: open_range
        procedure :: advance
        procedure :: relevant
        procedure :: locate
        procedure :: matching_index => locate
        procedure :: start_index
        procedure :: start_channel => start_index
        procedure :: coefficient
    end type
contains
    subroutine initialize(self,orbital,eol,direct)
        class(group_cursor), intent(inout) :: self
        integer, intent(in) :: orbital
        logical, intent(in) :: eol,direct
        self%orbital=orbital
        self%eol=eol
        self%direct=direct
        self%indexed=.not.direct .and. allocated(replay_index%slots)
        self%column=0
        if (direct) then
            allocate(self%requested(orbital_count))
            self%requested=.false.
            self%requested(orbital)=.true.
        else
            self%column=replay_index%column(orbital)
        end if
    end subroutine

    subroutine open_range(self,block,channel)
        class(group_cursor), intent(inout) :: self
        integer, intent(in) :: block,channel
        integer(int64) :: first
        if (self%direct) then
            self%position=angular_input%current%channel_offsets(channel-30)
            self%last=angular_input%current%channel_offsets(channel-29)
        else
            call contraction_bounds(block,channel,first,self%last)
            self%position=first-1
        end if
    end subroutine

    logical function advance(self) result(has_next_group)
        class(group_cursor), intent(inout) :: self

        if (self%direct) then
            has_next_group=.false.
            do while (self%position<self%last)
                self%position=self%position+1
                if (.not.self%window%selected(self%position)) cycle
                self%label=angular_input%current%labels(self%position)
                has_next_group=.true.
                exit
            end do
            return
        end if
        if (self%column>0) then
            has_next_group=replay_index%next_match(self%column,self%position,self%last)
        else
            self%position = self%position + 1
            has_next_group = self%position <= self%last
        end if
        if (has_next_group) self%label = contracted_labels(self%position)
    end function

    logical function relevant(self,one_electron) result(selected)
        class(group_cursor), intent(inout) :: self
        logical, intent(in) :: one_electron
        selected=.false.
        if (one_electron) then
            self%first=mod(self%label,orbital_index_radix)
            self%partner=self%label/orbital_index_radix
            if (self%first/=self%orbital .and. self%partner/=self%orbital) return
        else
            call decode_mcp_label(self%label,.false.,self%orbitals)
            self%matches=count(self%orbitals==self%orbital)
            if (self%matches==0) return
        end if
        selected=.true.
    end function

    integer function locate(self,kind,label,labels,n) result(position)
        class(group_cursor), intent(inout) :: self
        integer, intent(in) :: kind,label,n
        integer, allocatable, intent(in) :: labels(:)
        integer :: i
        if (self%indexed) then
            position=replay_index%find(kind,label)
        else
            position=0
            do i=1,n
                if (labels(i)/=label) cycle
                position=i
                exit
            end do
        end if
    end function

    subroutine start_index(self,multipole_rank,diagonal_y,diagonal_x)
        class(group_cursor), intent(inout) :: self
        integer, intent(in) :: multipole_rank,diagonal_y,diagonal_x
        if (.not.self%indexed) return
        if (diagonal_x>0) then
            call replay_index%start_channel(multipole_rank,y_potential_coefficient_labels(:diagonal_y), &
                exchange_coefficient_labels(:diagonal_x))
        else
            call replay_index%start_channel(multipole_rank,y_potential_coefficient_labels(:diagonal_y),[integer ::])
        end if
    end subroutine

    real(real64) function coefficient(self) result(value)
        class(group_cursor), intent(in) :: self
        if (self%direct) then
            value=self%window%values(self%position)
        else
            value=contracted_values(self%position)
        end if
    end function
end module potential_cursor_base
