module transfer_cursor
    use iso_fortran_env, only: int32, int64, real64
    use transfer_columns, only: read_columns, finish_columns
    implicit none (type, external)
    private
    type, public :: column_cursor
        integer :: stream
        integer(int64) :: payload,records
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
    end subroutine

    subroutine finish(self)
        class(column_cursor), intent(in) :: self
        call finish_columns(self%stream,self%payload,self%records)
    end subroutine
end module transfer_cursor
