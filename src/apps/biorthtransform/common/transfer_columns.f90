module transfer_columns
    use iso_fortran_env, only: real64, int32, int64
    use input_error_handling, only: fail_file_io
    implicit none (type, external)
    private
    public :: read_columns,finish_columns
contains
    subroutine read_columns(stream,payload,records,first,bra,ket,weights)
        integer, intent(in) :: stream
        integer(int64), intent(in) :: payload,records,first
        integer(int32), intent(out) :: bra(:),ket(:)
        real(real64), intent(out) :: weights(:)
        integer(int64) :: column
        integer :: status
        column = 4_int64*records
        read(stream,pos=payload+4_int64*(first-1),iostat=status) bra
        if (status == 0) read(stream,pos=payload+column+4_int64*(first-1),iostat=status) ket
        if (status == 0) read(stream,pos=payload+2*column+8_int64*(first-1),iostat=status) weights
        if (status /= 0) call fail_file_io("Read BIO-COL2 window",status,"Truncated payload")
    end subroutine

    subroutine finish_columns(stream,payload,records)
        integer, intent(in) :: stream
        integer(int64), intent(in) :: payload,records
        integer :: status
        read(stream,pos=payload+16_int64*records,iostat=status)
        if (status/=0) call fail_file_io("Position BIO-COL2 group",status,"Truncated payload")
    end subroutine
end module transfer_columns
