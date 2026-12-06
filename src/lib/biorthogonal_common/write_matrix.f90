module write_matrix_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: write_matrix
contains

    subroutine write_matrix(matrix, printed_row_count, printed_column_count, matrix_row_capacity, matrix_column_capacity)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: output_unit
        use, intrinsic :: iso_fortran_env, only: real64
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: printed_row_count
        integer, intent(in) :: printed_column_count
        integer, intent(in) :: matrix_row_capacity
        integer, intent(in) :: matrix_column_capacity
        real(real64), intent(in) :: matrix(matrix_row_capacity,matrix_column_capacity)

        ! Local declarations
        integer :: row_index, column_index

        do row_index = 1, printed_row_count
            write (output_unit, '("0",i5,2x,4(1x,es14.6e3),/,(" ",7x,4(1x,es14.6e3)))') row_index, &
                (matrix(row_index,column_index), column_index=1,printed_column_count)
        end do

        return
    end subroutine write_matrix
end module write_matrix_interface
