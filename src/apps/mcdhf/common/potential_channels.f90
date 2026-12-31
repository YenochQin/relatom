module potential_channels
    use iso_fortran_env, only: real64
    use potential_cursor_base, only: group_cursor
    use angular_contractions, only: demand_capacity
    use angular_group_operations, only: scan_window_block
    use orbital_csf_basis, only: csf_count
    use hamiltonian_symmetry_blocks, only: csf_counts_by_block
    implicit none (type,external)
    private
    type, public, extends(group_cursor) :: potential_cursor
    contains
        procedure :: begin_groups
        procedure :: selected_group
        procedure :: normalized_sum
    end type
contains
    subroutine begin_groups(self,block,channel)
        class(potential_cursor), intent(inout) :: self
        integer, intent(in) :: block,channel
        csf_count=csf_counts_by_block(block)
        if (self%direct) call scan_window_block(block,self%window,max(1,demand_capacity), &
            eol=self%eol,required=self%requested,only_channel=channel)
        call self%open_range(block,channel)
    end subroutine

    logical function selected_group(self,one_electron) result(selected)
        class(potential_cursor), intent(inout) :: self
        logical, intent(in) :: one_electron
        selected=.false.
        do while (self%advance())
            if (.not.self%relevant(one_electron)) cycle
            selected=.true.
            exit
        end do
    end function

    real(real64) function normalized_sum(self) result(value)
        class(potential_cursor), intent(inout) :: self
        value=self%coefficient()
        value=0.5_real64*value/self%weight
    end function
end module potential_channels
