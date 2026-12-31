module transfer_cursor
    use iso_fortran_env, only: int32, int64, real64
    use transfer_columns, only: read_columns, finish_columns
    use biorthogonal_profile, only: profile_enabled, report_window
    use biorthogonal_staging, only: segment_capacity
    implicit none (type, external)
    private
    type, public :: column_cursor
        integer :: stream
        integer(int64) :: payload,records
        integer(int64) :: loads=0, loaded=0
    contains
        procedure :: read => read_segment
        procedure :: finish
    end type
contains
    subroutine read_segment(self,first,bra,ket,weights)
        class(column_cursor), intent(inout) :: self
        integer(int64), intent(in) :: first
        integer(int32), intent(out) :: bra(:),ket(:)
        real(real64), intent(out) :: weights(:)
        call read_columns(self%stream,self%payload,self%records,first,bra,ket,weights)
        self%loads = self%loads+1
        self%loaded = self%loaded+size(weights,kind=int64)
    end subroutine

    subroutine finish(self)
        class(column_cursor), intent(in) :: self
        call finish_columns(self%stream,self%payload,self%records)
        if (profile_enabled) call report_window(int(min(self%records,int(segment_capacity(),int64))),self%loads,self%loaded)
    end subroutine
end module transfer_cursor
